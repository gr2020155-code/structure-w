"""Added after the main run: at n = 30 the farthest cells reached the box face, so repeat up to n = 24.
Run: python -X utf8 -B layers_cells_check.py"""
import math, numpy as np
from multiprocessing import Pool
src = open('layers_cells.py', encoding='utf-8').read().replace('L, NMAX, NC = 96.0, 30, 60', 'L, NMAX, NC = 96.0, 24, 60')
exec(src[:src.index("if __name__")])

if __name__ == '__main__':
    with Pool(3) as p: out = p.map(run, range(301, 307))
    S = np.mean([o[1] for o in out], 0); M = np.mean([o[2] for o in out], 0)
    print('farthest cell coordinate:', round(max(o[3] for o in out), 1), 'of half box', L / 2)
    w = np.zeros(NMAX + 1); w[1:] = M[1:] / S[1:]
    for a in (5, 8, 12):
        d, c = d_of(w, a, NMAX)
        print(f'window {a}..{NMAX}: c = {c:.4f}; d(n>=1) = {d:+.3f} (1/alpha {137.280+1.6977*d:.3f}); d(n>=2) = {d-w[1]/c:+.3f} (1/alpha {137.280+1.6977*(d-w[1]/c):.3f})')
