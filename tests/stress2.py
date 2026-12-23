#!/usr/bin/env python3
"""More checks for the threaded library, on the files stress.py left in WORK_DIR:
same bytes for any thread count, odd band counts, data races, failed allocations, a no-threads build.

usage: stress2.py WORK_DIR RELEASE_EXE TSAN_EXE ALLOCTEST_EXE NOTHREADS_EXE
The level comes from the environment variable IMGPACK_LEVEL (1 fast, 2 max).
Exit code 0 only if every check passed."""
import subprocess, os, sys, glob, time
from concurrent.futures import ThreadPoolExecutor

if len(sys.argv) < 6: sys.exit(__doc__)
W, EXE, TSAN, AF, NOTHR = sys.argv[1:6]
files = sorted(glob.glob(f'{W}/[0-9][0-9][0-9].in'))
rd = lambda p: open(p, 'rb').read()
def sh(cmd, env=None, t=1800): return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=t, env=env)
SANTXT = (b'Sanitizer', b'runtime error')
t0 = time.perf_counter()
def det(f):
    o1, o8, on = f + '.t1', f + '.t8', f + '.nt'
    a = sh([EXE, 'c', f, o1, '-n', '-t', '1']); b = sh([EXE, 'c', f, o8, '-n', '-t', '8']); c = sh([NOTHR, 'c', f, on, '-n'])
    same = a.returncode == b.returncode == c.returncode == 0 and rd(o1) == rd(o8) == rd(on)
    d = sh([EXE, 'd', o8, f + '.r1', '-t', '1']); e = sh([NOTHR, 'd', o1, f + '.r8'])
    return same, d.returncode == 0 and e.returncode == 0 and rd(f + '.r1') == rd(f) == rd(f + '.r8')
def bands(job):
    f, nb = job; o = f'{f}.b{nb}'
    a = sh([EXE, 'c', f, o, '-t', '4', '-b', str(nb)]); d = sh([EXE, 'd', o, o + '.out', '-t', '4'])
    return a.returncode == 0 and d.returncode == 0 and rd(o + '.out') == rd(f)
def tsan(f):
    o = f + '.ts'
    a = sh([TSAN, 'c', f, o, '-t', '8', '-b', '8']); d = sh([TSAN, 'd', o, o + '.out', '-t', '8'])
    clean = a.returncode == 0 and d.returncode == 0 and not a.stderr.strip() and not d.stderr.strip()
    return clean and rd(o + '.out') == rd(f), (a.stderr + d.stderr)[:400]
def af(job):
    f, n, mode = job; env = dict(os.environ, IMGPACK_FAIL_AT=str(n)); o = f'{f}.af{mode}{n}'
    if mode == 'c':
        r = sh([AF, 'c', f, o, '-t', '3', '-b', '3'], env=env)
        if any(x in r.stderr for x in SANTXT) or r.returncode < 0: return 'CRASH ' + r.stderr.decode(errors='replace')[:300]
        if r.returncode == 0:
            d = sh([EXE, 'd', o, o + '.out'])
            return 'packed; restores exactly' if d.returncode == 0 and rd(o + '.out') == rd(f) else 'WRONG OUTPUT'
        return 'reported out of memory' if r.returncode == 2 and b'out of memory' in r.stderr else f'OTHER rc={r.returncode} {r.stderr[:100]}'
    r = sh([AF, 'd', f + '.good', o, '-t', '3'], env=env)
    if any(x in r.stderr for x in SANTXT) or r.returncode < 0: return 'CRASH ' + r.stderr.decode(errors='replace')[:300]
    if r.returncode == 0: return 'unpacked exactly' if rd(o) == rd(f) else 'WRONG OUTPUT'
    return 'reported out of memory' if r.returncode == 2 and b'out of memory' in r.stderr else f'OTHER rc={r.returncode} {r.stderr[:100]}'
mid = [f for f in files if 50_000 < os.path.getsize(f) < 1_300_000]
small = [f for f in files if os.path.getsize(f) < 1_300_000]
aft = [f for f in files if 300_000 < os.path.getsize(f) < 520_000][:2] or mid[:2]
for f in aft: assert sh([EXE, 'c', f, f + '.good', '-t', '3', '-b', '3']).returncode == 0
with ThreadPoolExecutor(8) as ex:
    D = list(ex.map(det, files))
    B = list(ex.map(bands, [(f, nb) for f in small for nb in (2, 3, 7, 16, 255)]))
    AFR = list(ex.map(af, [(f, n, m) for f in aft for m in 'cd' for n in range(1, 91)]))
with ThreadPoolExecutor(3) as ex: T = list(ex.map(tsan, mid[:30]))
print(f'{len(files)} files; extra checks took {time.perf_counter() - t0:.0f}s')
print(f'same bytes with 1 thread, 8 threads and the no-threads build: {sum(d[0] for d in D)} of {len(D)}')
print(f'restores exactly whichever build or thread count unpacks it:   {sum(d[1] for d in D)} of {len(D)}')
print(f'forced band counts 2, 3, 7, 16, 255 restore exactly:           {sum(B)} of {len(B)}')
print(f'race detector (8 threads, 8 bands) clean and exact:            {sum(t[0] for t in T)} of {len(T)}')
for t in T:
    if not t[0]: print('   ', t[1][:300]); break
print(f'allocation made to fail at each of the first 90 points, pack and unpack ({len(AFR)} runs):')
for k in sorted(set(AFR)): print(f'  {AFR.count(k):4d}  {k}')
ok_af = ('packed; restores exactly', 'reported out of memory', 'unpacked exactly')
failed = not (all(d[0] and d[1] for d in D) and all(B) and all(t[0] for t in T) and all(a in ok_af for a in AFR))
print('\nRESULT:', 'FAILED' if failed else 'all checks passed')
sys.exit(1 if failed else 0)
