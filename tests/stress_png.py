#!/usr/bin/env python3
"""Stress test for imgpack's PNG support: PNGs from several writers and with every zlib setting,
photographs, drawings and pictures that were JPEGs once, exact restore, each of the three PNG
modes and each way of coding a band forced in turn, a sanitizer build, broken PNGs, damaged
packed files, and files packed by earlier releases (tests/old_format), which must still unpack.

usage: stress_png.py PHOTO_DIR WORK_DIR RELEASE_EXE SANITIZER_EXE STATS_EXE [SAMPLE_DIR]

PHOTO_DIR   folder with a few JPEG photos (the same one stress.py uses); they are turned into PNGs
WORK_DIR    scratch folder; created if missing, may be reused
STATS_EXE   a build with -DIMGPACK_STATS, used to see which mode a file was packed in and how its bands were coded
SAMPLE_DIR  optional folder of unrelated images; its .png files are used as they are

Needs ImageMagick's `magick` for most variants. PNGs with known zlib settings are written by this
script with Python's zlib module. `sips` (macOS), Pillow and OpenCV are used when present, for PNGs
from other writers; cjxl (libjxl) is optional and only used for a size comparison. The PNGs in
tests/png_samples were written by a Chromium browser's canvas, which compresses with miniz.
The level comes from the environment variable IMGPACK_LEVEL (1 fast, 2 max). IMGPACK_DAMAGE=N makes
the damaged-file test N times as long (690 files by default).
Exit code 0 only if every check passed."""
import subprocess, hashlib, os, sys, struct, time, random, glob, zlib, re
from concurrent.futures import ThreadPoolExecutor

if len(sys.argv) < 6: sys.exit(__doc__)
SRC, W, EXE, SAN, STA = sys.argv[1:6]
SAMP = sys.argv[6] if len(sys.argv) > 6 else None
HERE = os.path.dirname(os.path.abspath(__file__))
MAXLV = os.environ.get('IMGPACK_LEVEL') == '2'
DMG = max(1, int(os.environ.get('IMGPACK_DAMAGE', '1')))
os.makedirs(W, exist_ok=True)
rd = lambda p: open(p, 'rb').read()
sha = lambda b: hashlib.sha256(b).hexdigest()
class Missing:
    returncode = 127; stdout = b''; stderr = b''
def sh(cmd, inp=None, t=300, env=None):
    try: return subprocess.run(cmd, input=inp, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=t, env=env)
    except FileNotFoundError: return Missing()
rnd = random.Random(11)
photos = sorted(p for p in glob.glob(os.path.join(SRC, '*')) if p.lower().endswith(('.jpg', '.jpeg')))
if not photos: sys.exit(f'no .jpg files in {SRC}')
REAL_ZLIB = 'ng' not in zlib.ZLIB_RUNTIME_VERSION.lower()      # some systems ship zlib-ng under zlib's name; its output is not zlib's
corpus = []          # (group, name, bytes)

# ---- a PNG writer with every zlib setting exposed ----
def chunk(t, d): return struct.pack('>I', len(d)) + t + d + struct.pack('>I', zlib.crc32(t + d) & 0xffffffff)
def filt_rows(raw, w, h, bpp, types):
    """PNG-filters h rows of w*bpp bytes; row y uses filter types[y % len(types)]."""
    out = bytearray(); st = w * bpp; prev = bytes(st)
    for y in range(h):
        row = raw[y * st:(y + 1) * st]; ft = types[y % len(types)]
        if ft == 0: f = row
        elif ft == 1: f = bytes((row[i] - (row[i - bpp] if i >= bpp else 0)) & 255 for i in range(st))
        elif ft == 2: f = bytes((row[i] - prev[i]) & 255 for i in range(st))
        elif ft == 3: f = bytes((row[i] - (((row[i - bpp] if i >= bpp else 0) + prev[i]) >> 1)) & 255 for i in range(st))
        else:
            f = bytearray(st)
            for i in range(st):
                a = row[i - bpp] if i >= bpp else 0; b = prev[i]; c = prev[i - bpp] if i >= bpp else 0
                p = a + b - c; pa = abs(p - a); pb = abs(p - b); pc = abs(p - c)
                f[i] = (row[i] - (a if pa <= pb and pa <= pc else (b if pb <= pc else c))) & 255
        out.append(ft); out += f; prev = row
    return bytes(out)
STRAT = {'default': zlib.Z_DEFAULT_STRATEGY, 'filtered': zlib.Z_FILTERED, 'huffman': zlib.Z_HUFFMAN_ONLY, 'rle': zlib.Z_RLE, 'fixed': zlib.Z_FIXED}
def zpng(w, h, ctype, depth, filtered, level=6, strat='filtered', mem=8, wbits=15, idat=0, step=0, before=b'', after=b''):
    c = zlib.compressobj(level, zlib.DEFLATED, wbits, mem, STRAT[strat])
    z = (c.compress(filtered) if not step else b''.join(c.compress(filtered[o:o + step]) for o in range(0, len(filtered), step))) + c.flush()
    body = chunk(b'IDAT', z) if not idat else b''.join(chunk(b'IDAT', z[o:o + idat]) for o in range(0, len(z), idat))
    return b'\x89PNG\r\n\x1a\n' + chunk(b'IHDR', struct.pack('>IIBBBBB', w, h, depth, ctype, 0, 0, 0)) + before + body + after + chunk(b'IEND', b'')

def raw_rgb(path, w, h):
    r = sh(['magick', path, '-resize', f'{w}x{h}!', '-depth', '8', 'rgb:-'])
    if r.returncode == 0 and len(r.stdout) == w * h * 3: return r.stdout
    return bytes((x * 3 + y * 5 + (x * y) % 7 + rnd.randrange(6)) & 255 for y in range(h) for x in range(w) for _ in range(3))     # no ImageMagick: a synthetic picture
t0 = time.perf_counter()
p0 = photos[0]
rgb = raw_rgb(p0, 480, 360)
fa = filt_rows(rgb, 480, 360, 3, [1, 2])                                   # sub and up filters
fg = filt_rows(rgb[1::3], 250, 264, 1, [1, 2])                             # one channel as a grey image, 251 bytes a row
fb = filt_rows(raw_rgb(p0, 160, 120), 160, 120, 3, [4, 3, 0, 1, 2])        # all five
noise = bytearray(rnd.getrandbits(8) for _ in range(120 * 901)); noise[::901] = bytes(120)      # incompressible rows: zlib falls back to stored blocks
runs = bytearray()
while len(runs) < 200 * 601: runs += bytes([rnd.choice((0, 0, 255, 9))]) * rnd.choice((1, 2, 3, 5, 40, 257, 258, 259, 700))
runs = runs[:200 * 601]; runs[::601] = bytes(200)
mixed = bytearray(fa[:60 * 1441]) + bytearray(rnd.getrandbits(8) for _ in range(40 * 1441)) + bytearray(fa[100 * 1441:200 * 1441])
mixed[60 * 1441:100 * 1441:1441] = bytes(40)
G1 = 'PNGs written with zlib'
for lv in range(10):
    corpus.append((G1, f'photo, level {lv}, filtered', zpng(480, 360, 2, 8, fa, lv, 'filtered')))
    corpus.append((G1, f'photo, level {lv}, default strategy, memory level 9', zpng(480, 360, 2, 8, fa, lv, 'default', 9)))
for st in ('huffman', 'rle', 'fixed'):
    corpus.append((G1, f'photo, level 6, {st}', zpng(480, 360, 2, 8, fa, 6, st)))
for mem in (1, 3, 6):
    corpus.append((G1, f'photo, level 6, memory level {mem}', zpng(480, 360, 2, 8, fa, 6, 'filtered', mem)))
for wb in (9, 11, 13):
    corpus.append((G1, f'photo, level 9, window 2^{wb}', zpng(480, 360, 2, 8, fa, 9, 'filtered', 8, wb)))
corpus += [(G1, 'photo, all five filters, level 7', zpng(160, 120, 2, 8, fb, 7)),
           (G1, 'photo, IDAT chunks of 8192', zpng(480, 360, 2, 8, fa, 6, idat=8192)),
           (G1, 'photo, IDAT chunks of 1 byte', zpng(160, 120, 2, 8, fb, 6, idat=1)),
           (G1, 'photo, fed to zlib row by row', zpng(480, 360, 2, 8, fa, 6, step=1441)),
           (G1, 'photo, text chunks before and after', zpng(480, 360, 2, 8, fa, 6, before=chunk(b'tEXt', b'Comment\0hello') + chunk(b'pHYs', bytes(9)), after=chunk(b'tIME', bytes(7)))),
           (G1, 'noise (stored blocks), level 6', zpng(900, 120, 0, 8, bytes(noise), 6)),
           (G1, 'noise, level 6, memory level 9', zpng(900, 120, 0, 8, bytes(noise), 6, 'filtered', 9)),
           (G1, 'photo then noise then photo, level 6', zpng(480, 200, 2, 8, bytes(mixed), 6)),
           (G1, 'long runs, level 6', zpng(600, 200, 0, 8, bytes(runs), 6)),
           (G1, 'long runs, level 1, rle', zpng(600, 200, 0, 8, bytes(runs), 1, 'rle')),
           (G1, 'long runs, level 9, default', zpng(600, 200, 0, 8, bytes(runs), 9, 'default')),
           (G1, 'all zero, level 6', zpng(600, 200, 0, 8, bytes(200 * 601), 6)),
           (G1, 'one pixel', zpng(1, 1, 0, 8, b'\0\x80', 6)),
           (G1, 'just under two windows', zpng(250, 260, 0, 8, fg[:260 * 251], 6)),          # 65260 bytes: zlib's window slides near the end
           (G1, 'just over two windows', zpng(250, 262, 0, 8, fg[:262 * 251], 9))]

# ---- drawings: flat colour, a tile stamped several times, a few specks; the packer codes such bands as drawings ----
def drawing(w, h, bpp, seed, ncol=7, specks=60):
    r = random.Random(seed)
    cols = [bytes(r.randrange(256) for _ in range(bpp)) for _ in range(ncol)]
    img = [[0] * w for _ in range(h)]
    for _ in range(40):
        x0, y0 = r.randrange(w), r.randrange(h); x1, y1 = min(w, x0 + r.randrange(4, w // 2)), min(h, y0 + r.randrange(3, h // 3)); c = r.randrange(ncol)
        for y in range(y0, y1): img[y][x0:x1] = [c] * (x1 - x0)
    tile = [[(x // 3 + y // 2) % 3 + ncol - 3 for x in range(24)] for y in range(16)]
    for _ in range(12):
        x0, y0 = r.randrange(w - 24), r.randrange(h - 16)
        for y in range(16): img[y0 + y][x0:x0 + 24] = tile[y]
    if bpp == 0: return img                                           # the colour numbers themselves, for a palette image
    out = bytearray(b''.join(cols[c] for row in img for c in row))
    for _ in range(w * h // specks): o = r.randrange(len(out)); out[o] = (out[o] + r.randrange(1, 9)) & 255
    return bytes(out)
G7 = 'drawings'
dw, dh = 320, 200
idx = drawing(dw, dh, 0, 5, 16)
plte = chunk(b'PLTE', bytes(rnd.randrange(256) for _ in range(48)))
bits1 = b''.join(bytes(sum((1 if row[x + k] & 1 else 0) << (7 - k) for k in range(8)) for x in range(0, dw, 8)) for row in idx)
half = drawing(480, 180, 3, 9) + rgb[:480 * 180 * 3]                 # a drawing above, a photograph below
corpus += [(G7, 'RGB', zpng(dw, dh, 2, 8, filt_rows(drawing(dw, dh, 3, 1), dw, dh, 3, [0]), 6)),
           (G7, 'RGB, sub and up filters, level 9', zpng(dw, dh, 2, 8, filt_rows(drawing(dw, dh, 3, 2), dw, dh, 3, [1, 2]), 9)),
           (G7, 'RGB, no specks', zpng(dw, dh, 2, 8, filt_rows(drawing(dw, dh, 3, 3, specks=10 ** 9), dw, dh, 3, [0]), 6)),
           (G7, 'RGBA', zpng(dw, dh, 6, 8, filt_rows(drawing(dw, dh, 4, 4), dw, dh, 4, [0, 4]), 6)),
           (G7, 'grey', zpng(dw, dh, 0, 8, filt_rows(drawing(dw, dh, 1, 6), dw, dh, 1, [0]), 6)),
           (G7, 'grey, 16 bits', zpng(dw, dh, 0, 16, filt_rows(drawing(dw, dh, 2, 7), dw, dh, 2, [0, 1]), 6)),
           (G7, 'RGB, 16 bits', zpng(dw, dh, 2, 16, filt_rows(drawing(dw, dh, 6, 8), dw, dh, 6, [0]), 6)),
           (G7, 'palette', zpng(dw, dh, 3, 8, filt_rows(bytes(c for row in idx for c in row), dw, dh, 1, [0]), 9, 'default', before=plte)),
           (G7, 'black and white, 1 bit', zpng(dw, dh, 0, 1, filt_rows(bits1, dw // 8, dh, 1, [0]), 9, 'default')),
           (G7, 'a drawing above a photo', zpng(480, 360, 2, 8, filt_rows(half, 480, 360, 3, [1]), 6)),
           (G7, 'one flat colour, 2000 x 40', zpng(2000, 40, 2, 8, filt_rows(bytes([200, 30, 90]) * 80000, 2000, 40, 3, [0]), 6))]
dm = sh(['magick', '-size', '400x300', 'xc:white', '-fill', '#3060c0', '-draw', 'rectangle 20,20 220,140', '-fill', '#d04020', '-draw', 'circle 300,200 300,260',
         '-stroke', 'black', '-draw', 'line 0,0 399,299', '-interlace', 'PNG', 'png:-'])
if dm.returncode == 0 and dm.stdout: corpus.append((G7, 'drawn by ImageMagick, interlaced', dm.stdout))

# ---- pictures that were JPEGs: every pixel is an output of the JPEG colour conversion, and the packer codes Y, Cb and Cr ----
JRR = [(91881 * (i - 128) + 32768) >> 16 for i in range(256)]; JBB = [(116130 * (i - 128) + 32768) >> 16 for i in range(256)]
JGR = [-46802 * (i - 128) for i in range(256)]; JGB = [-22554 * (i - 128) + 32768 for i in range(256)]
def as_decoded(px, variant=0, bright=0):
    """What libjpeg's conversion gives for the whole-number Y, Cb, Cr nearest to each pixel. variant: a decoder whose
    green table is one lower at some places. bright: added to Y, so that many pixels are clipped at 255."""
    cl = lambda v: 0 if v < 0 else (255 if v > 255 else v)
    out = bytearray(len(px))
    for i in range(0, len(px), 3):
        r, g, b = px[i], px[i + 1], px[i + 2]
        y = cl(((19595 * r + 38470 * g + 7471 * b + 32768) >> 16) + bright)
        cb = cl(((-11059 * r - 21709 * g + 32768 * b + 32768) >> 16) + 128); cr = cl(((32768 * r - 27439 * g - 5329 * b + 32768) >> 16) + 128)
        out[i] = cl(y + JRR[cr]); out[i + 2] = cl(y + JBB[cb])
        out[i + 1] = cl(y + ((JGB[cb] + JGR[cr]) >> 16) - (1 if variant and (cb * 7 + cr * 13) % 97 == 0 else 0))
    return bytes(out)
GJ = 'pictures that were JPEGs'
dec = as_decoded(rgb)
stray = bytearray(dec)
for _ in range(60):                                                    # a few pixels that no JPEG gives: the packer lists them
    o = 3 * rnd.randrange(480 * 360); stray[o:o + 3] = bytes(rnd.randrange(256) for _ in range(3))
rgba = bytearray(480 * 360 * 4); rgba[0::4] = dec[0::3]; rgba[1::4] = dec[1::3]; rgba[2::4] = dec[2::3]; rgba[3::4] = bytes((x * 5 + 40) & 255 for x in range(480 * 360))
corpus += [(GJ, 'as the decoder gives it', zpng(480, 360, 2, 8, filt_rows(dec, 480, 360, 3, [1, 2]), 6)),
           (GJ, 'with alpha', zpng(480, 360, 6, 8, filt_rows(bytes(rgba), 480, 360, 4, [1]), 6)),
           (GJ, 'a decoder whose green table differs', zpng(480, 360, 2, 8, filt_rows(as_decoded(rgb, variant=1), 480, 360, 3, [1, 2]), 6)),
           (GJ, 'with sixty other pixels', zpng(480, 360, 2, 8, filt_rows(bytes(stray), 480, 360, 3, [4]), 9)),
           (GJ, 'bright, many pixels clipped', zpng(480, 360, 2, 8, filt_rows(as_decoded(rgb, bright=70), 480, 360, 3, [1, 2]), 6)),
           (GJ, 'decoded above, not decoded below', zpng(480, 360, 2, 8, filt_rows(dec[:480 * 180 * 3] + rgb[480 * 180 * 3:], 480, 360, 3, [1]), 6))]
MUST_YCC = ('as the decoder gives it', 'with alpha', 'a decoder whose green table differs', 'with sixty other pixels')
for k, crop in enumerate(('640x480+16+32', '640x480+13+7')):                 # and from a real decoder, the second cut off the JPEG's block grid
    r = sh(['magick', p0, '-crop', crop, '+repage', '-strip', 'png:-'])
    if r.returncode == 0 and r.stdout: corpus.append((GJ, f'a photo as ImageMagick decodes it, cut at {crop[8:]}', r.stdout))

# ---- PNGs from other writers ----
def magick_variants(k):
    j = photos[k]; n = k + 1; out = []; G = 'PNGs from ImageMagick'
    def m(*a): return sh(['magick', j, *a, 'png:-']).stdout
    out += [(G, f'photo{n} ' + nm, v) for nm, v in [
        ('1024x768, default settings', m('-resize', '1024x768')),
        ('1024x768, no compression', m('-resize', '1024x768', '-quality', '05')),
        ('1024x768, zlib level 3', m('-resize', '1024x768', '-quality', '35')),
        ('1024x768, zlib level 9', m('-resize', '1024x768', '-quality', '95')),
        ('full size, zlib level 1', m('-quality', '15')),
        ('interlaced', m('-resize', '800x600', '-interlace', 'PNG')),
        ('16 bits per channel', m('-resize', '400x300', '-depth', '16')),
        ('grey', m('-resize', '800x600', '-colorspace', 'Gray')),
        ('grey, 4 bits', m('-resize', '800x600', '-colorspace', 'Gray', '-depth', '4')),
        ('palette', m('-resize', '800x600', '-colors', '64')),
        ('with alpha', m('-resize', '800x600', '-alpha', 'set', '-channel', 'A', '-evaluate', 'set', '50%')),
    ]]
    if k == 0:
        out += [('tiny / odd sizes', f'crop {wh}', m('-gravity', 'center', '-crop', f'{wh}+0+0', '+repage')) for wh in ('1x1', '7x5', '17x13', '33x9', '250x3', '3x250')]
        out += [('tiny / odd sizes', 'black and white, 1 bit', m('-resize', '300x200', '-monochrome'))]
    return out
def other_writers():
    out = []; G = 'PNGs from other writers'; j = photos[0]; tmp = os.path.join(W, 'other')
    os.makedirs(tmp, exist_ok=True)
    if sh(['sips', '-s', 'format', 'png', j, '--resampleWidth', '800', '--out', tmp + '/sips.png']).returncode == 0: out.append((G, 'sips (macOS ImageIO)', rd(tmp + '/sips.png')))
    try:
        from PIL import Image, features
        im = Image.open(j).resize((800, 600))
        for nm, kw in (('default', {}), ('compress_level 1', {'compress_level': 1}), ('compress_level 9', {'compress_level': 9}), ('optimize', {'optimize': True})):
            im.save(tmp + '/pil.png', **kw); out.append((G, f'Pillow, {nm}', rd(tmp + '/pil.png')))
        im.convert('L').save(tmp + '/pil.png'); out.append((G, 'Pillow, grey', rd(tmp + '/pil.png')))
        im.convert('P').save(tmp + '/pil.png'); out.append((G, 'Pillow, palette', rd(tmp + '/pil.png')))
    except Exception: pass
    try:
        import cv2
        img = cv2.resize(cv2.imread(j), (800, 600))
        cv2.imwrite(tmp + '/cv.png', img); out.append((G, 'OpenCV, default', rd(tmp + '/cv.png')))
        cv2.imwrite(tmp + '/cv.png', img, [cv2.IMWRITE_PNG_COMPRESSION, 9]); out.append((G, 'OpenCV, compression 9', rd(tmp + '/cv.png')))
    except Exception: pass
    return out
with ThreadPoolExecutor(8) as ex:
    for lst in ex.map(magick_variants, range(len(photos))):
        corpus += [c for c in lst if c[2]]
corpus += other_writers()
GB = 'PNGs written by a browser'                        # Chromium's canvas.toBlob, which compresses with miniz: kept in the repository
for p in sorted(glob.glob(os.path.join(HERE, 'png_samples', '*.png'))):
    corpus.append((GB, os.path.basename(p), rd(p)))
if SAMP:
    for p in sorted(glob.glob(os.path.join(SAMP, '*'))):
        if p.lower().endswith('.png'): corpus.append(('sample PNGs', os.path.basename(p), rd(p)))

# ---- PNGs next to other data, and broken ones ----
base = next((c[2] for c in corpus if c[1] == 'photo1 1024x768, default settings'), corpus[0][2])
good = corpus[0][2]; jpg = rd(photos[0])
G5, G6 = 'PNG with other data', 'broken PNGs (stored unchanged)'
corpus += [(G5, '3 MB of data appended', base + os.urandom(3_000_000)), (G5, 'two PNGs back to back', base + good), (G5, 'JPEG, then PNG', jpg + base),
           (G5, 'PNG, then JPEG', base + jpg), (G5, '100 KB of data, then PNG', os.urandom(100_000) + base)]
def repl_idat(png, f):
    """Rewrites the (single) IDAT chunk's data with f(data), fixing its checksum."""
    p = 8
    while p < len(png):
        ln = struct.unpack('>I', png[p:p + 4])[0]
        if png[p + 4:p + 8] == b'IDAT': return png[:p] + chunk(b'IDAT', f(png[p + 8:p + 8 + ln])) + png[p + 12 + ln:]
        p += 12 + ln
    return png
badf = bytearray(fa); badf[1441 * 7] = 9                      # a filter type that does not exist
def flip(z, at): b = bytearray(z); b[at] ^= 0x10; return bytes(b)
corpus += [(G6, 'cut off at 60%', base[:int(len(base) * .6)]),
           (G6, 'one byte flipped in the image data', flip(base, len(base) // 2)),
           (G6, 'compressed data damaged, checksum repaired', repl_idat(good, lambda z: flip(z, len(z) // 2))),
           (G6, 'bytes after the end of the compressed data', repl_idat(good, lambda z: z + b'junk')),
           (G6, 'wrong Adler-32', repl_idat(good, lambda z: z[:-1] + bytes([z[-1] ^ 1]))),
           (G6, 'a filter type that does not exist', zpng(480, 360, 2, 8, bytes(badf), 6)),
           (G6, 'just the signature', b'\x89PNG\r\n\x1a\n'),
           (G6, 'signature and header only', good[:33]),
           (G6, 'width zero', b'\x89PNG\r\n\x1a\n' + chunk(b'IHDR', struct.pack('>IIBBBBB', 0, 5, 8, 2, 0, 0, 0)) + good[33:]),
           (G6, 'no IEND', good[:-12])]
REPACK = (G1, G7, GJ, 'PNGs from ImageMagick', 'PNGs from other writers', 'sample PNGs', GB, G5)    # groups whose files must come out smaller

def one(job):
    i, (g, nm, b) = job
    w = f'{W}/{i:03d}'; open(w + '.in', 'wb').write(b)
    for x in ('.imp', '.out', '.san.imp', '.jxl'):
        if os.path.exists(w + x): os.remove(w + x)
    res = {'g': g, 'nm': nm, 'n': len(b)}
    r = sh([EXE, 'c', w + '.in', w + '.imp'])
    d = sh([EXE, 'd', w + '.imp', w + '.out']) if r.returncode == 0 else None
    res['exact'] = bool(d and d.returncode == 0 and sha(rd(w + '.out')) == sha(b))
    res['packed'] = os.path.getsize(w + '.imp') if r.returncode == 0 else None
    s = sh([SAN, 'c', w + '.in', w + '.san.imp'], t=1800)      # sanitizer build: pack + built-in unpack under ASan/UBSan
    res['san'] = 'clean' if s.returncode == 0 and not s.stderr.strip() else f'rc={s.returncode} ' + s.stderr.decode(errors='replace')[:300]
    res['same'] = s.returncode == 0 and rd(w + '.san.imp') == rd(w + '.imp')
    st = sh([STA, 'c', w + '.in', w + '.st.imp', '-n', '-s']).stdout.decode(errors='replace')
    mm = re.search(r'png: mode (\w)', st); cc = re.search(r'(\d+) bytes of corrections', st)
    bb = re.search(r'bands: (\d+) plain, (\d+) drawing, (\d+) bit by bit \((\d+) by the second model\), (\d+) as Y/Cb/Cr', st)
    res['mode'] = mm.group(1) if mm else '-'; res['cor'] = int(cc.group(1)) if cc else None
    res['bands'] = tuple(int(x) for x in bb.groups()) if bb else (0, 0, 0, 0, 0)       # plain, drawing, bit by bit, of those by the second model, as Y/Cb/Cr
    res['forced'] = []                                       # each of the three modes in turn, wherever the packer can use it
    for m in '012':
        env = dict(os.environ, IMGPACK_PNG_MODE=m); o = f'{w}.m{m}'
        a = sh([EXE, 'c', w + '.in', o, '-n'], env=env); e = sh([EXE, 'd', o, o + '.out']) if a.returncode == 0 else None
        res['forced'].append(bool(e and e.returncode == 0 and sha(rd(o + '.out')) == sha(b)))
    res['kinds'] = []                                        # every band plain, every band as a drawing, drawings under mode C, and no band as Y/Cb/Cr
    for tag, ev in (('f0', {'IMGPACK_PNG_FLAT': '0'}), ('f1', {'IMGPACK_PNG_FLAT': '1'}), ('f1m2', {'IMGPACK_PNG_FLAT': '1', 'IMGPACK_PNG_MODE': '2'}), ('y0', {'IMGPACK_PNG_YCC': '0'})):
        env = dict(os.environ, **ev); o = f'{w}.{tag}'
        a = sh([EXE, 'c', w + '.in', o, '-n'], env=env); e = sh([EXE, 'd', o, o + '.out']) if a.returncode == 0 else None
        res['kinds'].append(bool(e and e.returncode == 0 and sha(rd(o + '.out')) == sha(b)))
    res['jxl'] = None
    if g in REPACK[:7]:
        open(w + '.png', 'wb').write(b)
        if sh(['cjxl', '--quiet', '-d', '0', '-e', '7', '--num_threads=1', w + '.png', w + '.jxl']).returncode == 0: res['jxl'] = os.path.getsize(w + '.jxl')
    return res
with ThreadPoolExecutor(8) as ex: R = list(ex.map(one, enumerate(corpus)))

print(f'{len(R)} PNG test files, built and checked in {time.perf_counter() - t0:.0f}s   (Python zlib {zlib.ZLIB_RUNTIME_VERSION})\n')
print(f"{'group':32s} {'files':>5s} {'exact':>6s} {'ASan/UBSan':>10s} {'same out':>8s} {'modes ok':>9s} {'kinds ok':>9s} {'A/B/C/stored':>13s} {'PNG KB':>9s} {'packed KB':>9s} {'vs PNG':>7s} {'vs JXL*':>8s}")
order = []
for r in R:
    if r['g'] not in order: order.append(r['g'])
for g in order:
    rs = [r for r in R if r['g'] == g]; both = [r for r in rs if r['jxl'] and r['packed']]
    tj = sum(r['n'] for r in rs); tl = sum(r['packed'] or 0 for r in rs)
    cmpj = f"{100 * (sum(r['packed'] for r in both) / sum(r['jxl'] for r in both) - 1):+7.1f}%" if both else '      --'
    md = '/'.join(str(sum(r['mode'] == m for r in rs)) for m in 'ABC-')
    print(f"{g:32s} {len(rs):5d} {sum(r['exact'] for r in rs):6d} {sum(r['san'] == 'clean' for r in rs):10d} {sum(r['same'] for r in rs):8d} "
          f"{sum(all(r['forced']) for r in rs):9d} {sum(all(r['kinds']) for r in rs):9d} {md:>13s} {tj / 1000:9.1f} {tl / 1000:9.1f} {100 * (tl / max(tj, 1) - 1):+6.1f}% {cmpj}")
print("* JPEG XL keeps the pixels, not the PNG file: it cannot give the same file back")
bad = [r for r in R if not r['exact'] or r['san'] != 'clean' or not r['same'] or not all(r['forced']) or not all(r['kinds'])]
stored = [r for r in R if r['g'] in REPACK and r['packed'] and r['packed'] >= r['n'] and r['n'] > 2000 and 'noise' not in r['nm']]
z = [r for r in R if r['g'] == G1 and r['n'] > 2000 and 'noise' not in r['nm']]
zx = [r for r in z if r['cor'] == 0]
bz = [r for r in R if r['g'] == GB and r['n'] > 2000]
bx = [r for r in bz if r['cor'] == 0 and r['mode'] == 'A']
print(f"\nPNGs written with zlib whose compression is reproduced from the settings alone, no corrections: {len(zx)} of {len(z)}" + ('' if REAL_ZLIB else '   (this Python uses zlib-ng, so not expected)'))
print(f"PNGs written by a browser (miniz) reproduced the same way, no corrections: {len(bx)} of {len(bz)}")
dr = [r for r in R if r['g'] == G7 and r['n'] > 2000 and r['mode'] in 'AC']
dx = [r for r in dr if r['bands'][1] + (r['bands'][2] if MAXLV else 0) > 0]
nbit = sum(1 for r in R if r['bands'][2]); n2 = sum(1 for r in R if r['bands'][3]); n1 = sum(1 for r in R if r['bands'][2] > r['bands'][3])
okbit = (n1 > 0 and n2 > 0) if MAXLV else nbit == 0
jp = [r for r in R if r['g'] == GJ and r['nm'] in MUST_YCC]
jx = [r for r in jp if r['bands'][4] > 0]
print(f"drawings with bands coded as drawings{' (or bit by bit)' if MAXLV else ''}: {len(dx)} of {len(dr)}")
print(f"files with bands coded bit by bit: {nbit}, by the first model {n1}, by the second {n2}   ({'both expected at the max level' if MAXLV else 'none expected at the fast level'})")
print(f"pictures that were JPEGs with bands coded as Y/Cb/Cr: {len(jx)} of {len(jp)}   (in all files: {sum(1 for r in R if r['bands'][4])})")
print(f"files that should pack but were stored unchanged: {len(stored)}")
for r in stored[:8]: print('  ', r['g'], '|', r['nm'], r['n'], '->', r['packed'])
print(f"problems: {len(bad)}")
for r in bad[:12]: print('  ', r['g'], '|', r['nm'], '| exact', r['exact'], '| san', r['san'][:200], '| same', r['same'], '| modes', r['forced'], '| kinds', r['kinds'])

# ---- files packed by earlier releases, which must still unpack: the first one with PNG support (another chunk type), and
# the second (name.r2-fast.imp, name.r2-max.imp), whose max level had one pixel model only ----
OLD = sorted(glob.glob(os.path.join(HERE, 'old_format', '*.imp')))
def old_png(f): return rd(os.path.join(os.path.dirname(f), os.path.basename(f).split('.')[0] + '.png'))
def oldfix(f):
    png = old_png(f); o = f'{W}/old_{os.path.basename(f)}.out'
    a = sh([EXE, 'd', f, o]); s2 = sh([SAN, 'd', f, o + '.san'], t=900)
    return a.returncode == 0 and rd(o) == png and s2.returncode == 0 and not s2.stderr.strip() and rd(o + '.san') == png
with ThreadPoolExecutor(8) as ex: O = list(ex.map(oldfix, OLD))
print(f"\nfiles packed by earlier releases unpack exactly, sanitizers clean: {sum(O)} of {len(O)}")

# ---- damaged packed files: the unpacker must reject them cleanly, never crash, hang or return a wrong file ----
def find(pred):
    return next((k for k, c in enumerate(corpus) if pred(k, c) and R[k]['packed'] and R[k]['packed'] < R[k]['n']), None)
targets = [(find(lambda k, c: R[k]['mode'] == 'A' and R[k]['n'] < 400_000 and c[0] == G1), '', 70), (find(lambda k, c: R[k]['n'] < 400_000 and R[k]['n'] > 20_000), '.m1', 50),
           (find(lambda k, c: R[k]['n'] < 400_000 and R[k]['n'] > 20_000), '.m2', 50), (find(lambda k, c: c[0] == 'tiny / odd sizes'), '', 40),
           (find(lambda k, c: 'noise' in c[1]), '.m0', 30),
           (find(lambda k, c: c[0] == G7 and c[1] == 'RGB'), '.f1', 60), (find(lambda k, c: c[0] == G7 and c[1] == 'RGBA'), '.f1m2', 40),
           (find(lambda k, c: c[0] == G7 and c[1] == 'a drawing above a photo'), '', 40),
           (find(lambda k, c: c[0] == GJ and c[1] == 'with sixty other pixels'), '', 60), (find(lambda k, c: c[0] == GJ and c[1] == 'a decoder whose green table differs'), '', 40),
           (find(lambda k, c: c[0] == GJ and c[1] == 'with alpha'), '.f1', 30), (find(lambda k, c: c[0] == GJ and c[1] == 'as the decoder gives it'), '.m2', 30)]
jobs = []
for idx, suffix, cnt in targets:
    if idx is None: continue
    f = f'{W}/{idx:03d}' + (suffix or '.imp')
    if not os.path.exists(f): continue
    goodp, orig = rd(f), corpus[idx][2]
    for k in range(cnt * DMG):
        b = bytearray(goodp); kind = k % 6
        if kind == 0: b[rnd.randrange(len(b))] ^= 1 << rnd.randrange(8)
        elif kind == 1: b[rnd.randrange(len(b))] = rnd.getrandbits(8)
        elif kind == 2: b = b[:rnd.randrange(len(b))]
        elif kind == 3:
            o = rnd.randrange(max(1, len(b) - 16)); b[o:o + 16] = os.urandom(16)
        elif kind == 4: b[rnd.randrange(min(len(b), 120))] = rnd.getrandbits(8)
        else: b = b + os.urandom(rnd.randrange(1, 64))
        jobs.append((len(jobs), bytes(b), orig))
for f, cnt in [(f, 30) for f in OLD if os.path.basename(f) in ('rgb.c.imp', 'interlaced.b.imp', 'drawing.bands5.imp', 'rgb.r2-max.imp', 'rgba.r2-max.imp')]:      # and old-format files
    goodp, orig = rd(f), old_png(f)
    for k in range(cnt * DMG):
        b = bytearray(goodp)
        if k % 3 == 0: b[rnd.randrange(len(b))] ^= 1 << rnd.randrange(8)
        elif k % 3 == 1: b = b[:rnd.randrange(len(b))]
        else:
            o = rnd.randrange(max(1, len(b) - 16)); b[o:o + 16] = os.urandom(16)
        jobs.append((len(jobs), bytes(b), orig))
def dmg(job):
    i, b, orig = job
    f = f'{W}/dmg_{i:05d}.imp'; o = f'{W}/dmg_{i:05d}.out'; open(f, 'wb').write(b)
    if os.path.exists(o): os.remove(o)
    try: r = sh([SAN, 'd', f, o], t=900)
    except subprocess.TimeoutExpired: return 'HANG'
    err = r.stderr.decode(errors='replace')
    if 'Sanitizer' in err or 'runtime error' in err or r.returncode < 0 or r.returncode > 2: return 'CRASH ' + err[:200]
    if r.returncode == 0: return 'accepted, output identical' if rd(o) == orig else 'ACCEPTED WRONG OUTPUT'
    return 'rejected cleanly'
with ThreadPoolExecutor(8) as ex: D = list(ex.map(dmg, jobs))
print(f'\ndamaged-file test ({len(D)} corrupted packed files, sanitizer build):')
for k in sorted(set(D)): print(f'  {D.count(k):4d}  {k}')
failed = bool(bad or stored or (REAL_ZLIB and len(zx) != len(z)) or len(bx) != len(bz) or len(dx) != len(dr) or not okbit or len(jx) != len(jp) or not OLD or not all(O)
              or any(d not in ('accepted, output identical', 'rejected cleanly') for d in D))
print('\nRESULT:', 'FAILED' if failed else 'all checks passed')
sys.exit(1 if failed else 0)
