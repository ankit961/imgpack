#!/usr/bin/env python3
"""Stress test for imgpack's JPEG support: many JPEG flavours built from a few photos, exact
restore, a sanitizer build, damaged packed files, and a size comparison with JPEG XL.
(stress_png.py does the same for PNG.)

usage: stress.py PHOTO_DIR WORK_DIR RELEASE_EXE SANITIZER_EXE [SAMPLE_DIR]

PHOTO_DIR   folder with a few baseline JPEG photos (three is plenty; each becomes about 20 test files)
WORK_DIR    scratch folder; created if missing, may be reused
SAMPLE_DIR  optional folder of unrelated .jpg and .png images, for more variety

Needs jpegtran, cjpeg and djpeg (libjpeg-turbo) and ImageMagick's `magick` to build the variants;
a variant whose tool is missing is skipped. cjxl and djxl (libjxl) are optional and only used for
the size comparison. The level comes from the environment variable IMGPACK_LEVEL (1 fast, 2 max).
Exit code 0 only if every check passed."""
import subprocess, hashlib, os, sys, struct, time, random, glob
from concurrent.futures import ThreadPoolExecutor

if len(sys.argv) < 5: sys.exit(__doc__)
SRC, W, EXE, SAN = sys.argv[1:5]
SAMP = sys.argv[5] if len(sys.argv) > 5 else None
os.makedirs(W, exist_ok=True)
rd = lambda p: open(p, 'rb').read()
sha = lambda b: hashlib.sha256(b).hexdigest()
class Missing:
    returncode = 127; stdout = b''; stderr = b''
def sh(cmd, inp=None, t=120):
    try: return subprocess.run(cmd, input=inp, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=t)
    except FileNotFoundError: return Missing()
random.seed(7)
photos = sorted(p for p in glob.glob(os.path.join(SRC, '*')) if p.lower().endswith(('.jpg', '.jpeg')))
if not photos: sys.exit(f'no .jpg files in {SRC}')
corpus = []          # (group, name, bytes)

# ---- group 1: the photos and awkward variants of them ----
tiff = b'MM\x00*' + struct.pack('>IH', 8, 1) + struct.pack('>HHIHH', 0x0112, 3, 1, 6, 0) + struct.pack('>I', 0)
exif = b'\xff\xe1' + struct.pack('>H', 8 + len(tiff)) + b'Exif\x00\x00' + tiff
vend = b'\xff\xe4' + struct.pack('>H', 40002) + bytes(random.getrandbits(8) for _ in range(40000))
def photo_variants(k):
    j = photos[k]; b = rd(j); other = rd(photos[(k + 1) % len(photos)]); n = k + 1
    ppm = os.path.join(W, f'photo{n}.ppm')
    open(ppm, 'wb').write(sh(['djpeg', j]).stdout)
    out = [('the photos', f'photo{n} as given', b)]
    out += [('awkward variants', f'photo{n} ' + name, v) for name, v in [
        ('EXIF + vendor segment', b[:2] + exif + vend + b[2:]),
        ('restart every MCU row', sh(['jpegtran', '-copy', 'all', '-restart', '1', j]).stdout),
        ('restart every 3 MCUs', sh(['jpegtran', '-copy', 'all', '-restart', '3B', j]).stdout),
        ('optimized Huffman', sh(['jpegtran', '-copy', 'all', '-optimize', j]).stdout),
        ('second JPEG appended', b + other),
        ('3 MB data appended', b + os.urandom(3_000_000)),
        ('6 MB data appended', b + os.urandom(6_000_000)),
        ('grayscale', sh(['cjpeg', '-quality', '85', '-grayscale', ppm]).stdout),
        ('4:2:2', sh(['cjpeg', '-quality', '85', '-sample', '2x1', ppm]).stdout),
        ('4:4:0', sh(['cjpeg', '-quality', '85', '-sample', '1x2', ppm]).stdout),
        ('q50', sh(['cjpeg', '-quality', '50', ppm]).stdout),
        ('q100', sh(['cjpeg', '-quality', '100', ppm]).stdout),
    ]]
    out += [('higher quality re-encodes', f'photo{n} ' + name, v) for name, v in [
        ('q90 4:2:0', sh(['cjpeg', '-quality', '90', ppm]).stdout),
        ('q95 4:4:4', sh(['cjpeg', '-quality', '95', '-sample', '1x1', ppm]).stdout),
        ('q97 4:2:0', sh(['cjpeg', '-quality', '97', ppm]).stdout),
    ]]
    out += [('must fall back to storing', f'photo{n} ' + name, v) for name, v in [
        ('progressive', sh(['jpegtran', '-copy', 'all', '-progressive', j]).stdout),
        ('arithmetic coded', sh(['jpegtran', '-copy', 'all', '-arithmetic', j]).stdout),
        ('truncated at 60%', b[:int(len(b) * .6)]),
        ('one byte flipped mid-scan', b[:len(b) // 2] + bytes([b[len(b) // 2] ^ 0x55]) + b[len(b) // 2 + 1:]),
    ]]
    if k == 0:
        for wh in ('1x1', '7x5', '8x8', '17x13', '33x9', '250x3'):
            out.append(('tiny / odd sizes', f'crop {wh}', sh(['magick', j, '-gravity', 'center', '-crop', f'{wh}+0+0', '+repage', '-quality', '88', 'jpg:-']).stdout))
        out += [('must fall back to storing', name, v) for name, v in [('empty file', b''), ('one byte', b'\xff'), ('just SOI', b'\xff\xd8\xff'),
                ('GIF file', sh(['magick', j, '-resize', '96x96', 'gif:-']).stdout), ('random 100 KB', os.urandom(100_000))]]
    return out
def sample_variants(p):
    f = os.path.basename(p)
    if f.lower().endswith(('.jpg', '.jpeg')): return [('unrelated images', f + ' (as shipped)', rd(p))]
    return [('unrelated images', f'{f} q{q}', sh(['magick', p, '-background', 'white', '-alpha', 'remove', '-sampling-factor', '4:2:0', '-quality', str(q), 'jpg:-']).stdout) for q in (75, 92)]
samples = sorted(p for p in glob.glob(os.path.join(SAMP, '*')) if p.lower().endswith(('.jpg', '.jpeg', '.png'))) if SAMP else []
t0 = time.perf_counter()
with ThreadPoolExecutor(8) as ex:
    for lst in list(ex.map(photo_variants, range(len(photos)))) + list(ex.map(sample_variants, samples)):
        for g, nm, b in lst:
            if b or g == 'must fall back to storing': corpus.append((g, nm, b))       # a variant whose tool is missing is skipped

def one(job):
    i, (g, nm, b) = job
    w = f'{W}/{i:03d}'; open(w + '.in', 'wb').write(b)
    for x in ('.imp', '.out', '.san.imp', '.jxl', '.back.jpg'):
        if os.path.exists(w + x): os.remove(w + x)
    res = {'g': g, 'nm': nm, 'n': len(b)}
    r = sh([EXE, 'c', w + '.in', w + '.imp'])
    d = sh([EXE, 'd', w + '.imp', w + '.out']) if r.returncode == 0 else None
    res['exact'] = bool(d and d.returncode == 0 and sha(rd(w + '.out')) == sha(b))
    res['packed'] = os.path.getsize(w + '.imp') if r.returncode == 0 else None
    s = sh([SAN, 'c', w + '.in', w + '.san.imp'], t=900)       # sanitizer build: pack + built-in unpack under ASan/UBSan
    res['san'] = 'clean' if s.returncode == 0 and not s.stderr.strip() else f'rc={s.returncode} ' + s.stderr.decode(errors='replace')[:300]
    res['same'] = s.returncode == 0 and rd(w + '.san.imp') == rd(w + '.imp')
    open(w + '.jpg', 'wb').write(b)
    x = sh(['cjxl', '--quiet', '--lossless_jpeg=1', '--num_threads=1', '-e', '7', w + '.jpg', w + '.jxl'])
    res['jxl'] = None
    if x.returncode == 0:
        y = sh(['djxl', '--quiet', '--num_threads=1', w + '.jxl', w + '.back.jpg'])
        if y.returncode == 0 and os.path.exists(w + '.back.jpg') and sha(rd(w + '.back.jpg')) == sha(b): res['jxl'] = os.path.getsize(w + '.jxl')
    return res
with ThreadPoolExecutor(8) as ex: R = list(ex.map(one, enumerate(corpus)))

print(f'{len(R)} test files, built and checked in {time.perf_counter() - t0:.0f}s\n')
print(f"{'group':28s} {'files':>5s} {'exact':>6s} {'ASan/UBSan':>10s} {'same out':>8s} {'JPEG KB':>9s} {'JXL KB':>9s} {'packed KB':>9s} {'vs JPEG':>8s} {'vs JXL':>7s}  no JXL")
order = []
for r in R:
    if r['g'] not in order: order.append(r['g'])
for g in order:
    rs = [r for r in R if r['g'] == g]; both = [r for r in rs if r['jxl'] is not None and r['packed']]
    tj = sum(r['n'] for r in rs); tl = sum(r['packed'] or 0 for r in rs)
    cmpj = f"{100 * (sum(r['packed'] for r in both) / sum(r['jxl'] for r in both) - 1):+6.1f}%" if both else '     --'
    jx = f"{sum(r['jxl'] for r in both) / 1000:9.1f}" if both else '       --'
    print(f"{g:28s} {len(rs):5d} {sum(r['exact'] for r in rs):6d} {sum(r['san'] == 'clean' for r in rs):10d} {sum(r['same'] for r in rs):8d} {tj / 1000:9.1f} {jx} {tl / 1000:9.1f} {100 * (tl / max(tj, 1) - 1):+7.1f}% {cmpj}  {len(rs) - len(both)}")
bad = [r for r in R if not r['exact'] or r['san'] != 'clean' or not r['same']]
stored = [r for r in R if r['g'] in ('the photos', 'higher quality re-encodes', 'unrelated images') and r['packed'] and r['packed'] >= r['n']]
print(f"\nfiles that should pack but were stored unchanged: {len(stored)}")
print(f"problems: {len(bad)}")
for r in bad[:12]: print('  ', r['g'], '|', r['nm'], '| exact', r['exact'], '| san', r['san'][:200], '| same', r['same'])

# ---- damaged packed files: the unpacker must reject them cleanly, never crash, hang or return a wrong file ----
def find(pred):
    return next((k for k, c in enumerate(corpus) if pred(c) and R[k]['packed']), None)
targets = [(find(lambda c: c[1] == 'crop 17x13'), 90), (find(lambda c: c[0] == 'unrelated images'), 60), (find(lambda c: c[1].endswith('as given')), 24)]
jobs = []
for idx, cnt in targets:
    if idx is None: continue
    good, orig = rd(f'{W}/{idx:03d}.imp'), corpus[idx][2]
    for k in range(cnt):
        b = bytearray(good); kind = k % 6
        if kind == 0: b[random.randrange(len(b))] ^= 1 << random.randrange(8)
        elif kind == 1: b[random.randrange(len(b))] = random.getrandbits(8)
        elif kind == 2: b = b[:random.randrange(len(b))]
        elif kind == 3:
            o = random.randrange(max(1, len(b) - 16)); b[o:o + 16] = os.urandom(16)
        elif kind == 4: b[random.randrange(min(len(b), 40))] = random.getrandbits(8)
        else: b = b + os.urandom(random.randrange(1, 64))
        jobs.append((len(jobs), bytes(b), orig))
def dmg(job):
    i, b, orig = job
    f = f'{W}/dmg_{i:03d}.imp'; o = f'{W}/dmg_{i:03d}.out'; open(f, 'wb').write(b)
    if os.path.exists(o): os.remove(o)
    try: r = sh([SAN, 'd', f, o], t=600)
    except subprocess.TimeoutExpired: return 'HANG'
    err = r.stderr.decode(errors='replace')
    if 'Sanitizer' in err or 'runtime error' in err or r.returncode < 0 or r.returncode > 2: return 'CRASH ' + err[:200]
    if r.returncode == 0: return 'accepted, output identical' if rd(o) == orig else 'ACCEPTED WRONG OUTPUT'
    return 'rejected cleanly'
with ThreadPoolExecutor(8) as ex: D = list(ex.map(dmg, jobs))
print(f'\ndamaged-file test ({len(D)} corrupted packed files, sanitizer build):')
for k in sorted(set(D)): print(f'  {D.count(k):4d}  {k}')
failed = bool(bad or stored or any(d not in ('accepted, output identical', 'rejected cleanly') for d in D))
print('\nRESULT:', 'FAILED' if failed else 'all checks passed')
sys.exit(1 if failed else 0)
