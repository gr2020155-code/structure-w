"""Layer counts on Poisson-Delaunay cells - rules: layers_cells_rules_2026-12-05.md.
Run: python -X utf8 -B layers_cells.py"""
import math, time
import numpy as np
from multiprocessing import Pool
from scipy.spatial import Delaunay
GAMMA = 0.5772156649015329
L, NMAX, NC = 96.0, 30, 60

def run(seed):
    g = np.random.default_rng(seed)
    n = g.poisson(L ** 3); X = g.uniform(-L / 2, L / 2, (n, 3))
    tri = Delaunay(X); ind, nb = tri.vertex_neighbor_vertices
    lo = np.full((n, 3), np.inf); hi = np.full((n, 3), -np.inf)
    T = tri.simplices
    for s in range(0, len(T), 500000):
        t = T[s:s + 500000]; P = X[t]
        A = 2 * (P[:, 1:] - P[:, :1]); rhs = (P[:, 1:] ** 2).sum(2) - (P[:, :1] ** 2).sum(2)
        det = np.linalg.det(A); ok = np.abs(det) > 1e-10
        cc = np.linalg.solve(A[ok], rhs[ok][:, :, None])[:, :, 0]; tt = t[ok]
        for c in range(4):
            np.minimum.at(lo, tt[:, c], cc); np.maximum.at(hi, tt[:, c], cc)
    del T, tri
    near = np.nonzero((np.abs(X) < 6).all(1))[0]
    cent = g.choice(near, NC, replace=False)
    S = np.zeros(NMAX + 1); M = np.zeros(NMAX + 1); far = 0.0
    seen = np.zeros(n, bool)
    for o in cent:
        seen[:] = False; seen[o] = True; front = np.array([o])
        for d in range(1, NMAX + 1):
            cnt = ind[front + 1] - ind[front]
            pos = np.repeat(ind[front] - np.cumsum(cnt) + cnt, cnt) + np.arange(cnt.sum())
            u = nb[pos]; u = u[~seen[u]]; u = np.unique(u); seen[u] = True; front = u
            S[d] += len(u)
            M[d] += ((lo[u] < X[o]) & (hi[u] > X[o])).sum() / 3
        far = max(far, float(np.abs(X[front]).max()))
    return seed, S / NC, M / NC, far

def d_of(w, a, b_=NMAX):
    n = np.arange(a, b_ + 1.0); y = n * w[a:b_ + 1]
    A = np.stack([np.ones_like(n), 1 / n, 1 / n ** 2], 1); co = np.linalg.lstsq(A, y, rcond=None)[0]
    c, b, e = co[0], co[1] / co[0], co[2] / co[0]
    k = np.arange(1, NMAX + 1.0)
    z2 = math.pi ** 2 / 6 - (1 / k ** 2).sum(); z3 = 1.2020569031595943 - (1 / k ** 3).sum()
    return GAMMA + (w[1:] / c - 1 / k).sum() + b * z2 + e * z3, c

if __name__ == '__main__':
    t0 = time.time()
    with Pool(3) as p: out = p.map(run, range(301, 307))
    S = np.mean([o[1] for o in out], 0); M = np.mean([o[2] for o in out], 0)
    print('farthest cell coordinate:', round(max(o[3] for o in out), 1), 'of half box', L / 2)
    print('S(1..6) =', np.round(S[1:7], 2)); print('M(1..6) =', np.round(M[1:7], 2))
    print('S(n), n=10,20,30:', np.round(S[[10, 20, 30]], 0), ' M:', np.round(M[[10, 20, 30]], 1))
    w = np.zeros(NMAX + 1); w[1:] = M[1:] / S[1:]
    for a in (5, 8, 14):
        per = []
        for o in out:
            ww = np.zeros(NMAX + 1); ww[1:] = o[2][1:] / o[1][1:]; per.append(d_of(ww, a)[0])
        d, c = d_of(w, a)
        print(f'window {a}..{NMAX}: c = {c:.4f}; pooled d = {d:+.3f}; seeds mean {np.mean(per):+.3f} +- {np.std(per, ddof=1)/len(per)**0.5:.3f}')
    n = np.arange(14, NMAX + 1.0)
    # kappa from S(n) = 4 pi n^2 / kappa^3 (1 + b/n + e/n^2)
    A = np.stack([np.ones_like(n), 1 / n, 1 / n ** 2], 1)
    s2 = np.linalg.lstsq(A, S[14:] / n ** 2, rcond=None)[0][0]; kap = (4 * math.pi / s2) ** (1 / 3)
    m1 = np.linalg.lstsq(A[:, :2], M[14:] / n, rcond=None)[0][0]; kap2 = (2 * math.pi * 1.458 / m1) ** 0.5
    cth = 1.458 * kap / 2
    print(f'kappa (transitions per unit length): from S {kap:.4f}, from M {kap2:.4f}; c = sigma*kappa/2 = {cth:.4f}')
    k = np.arange(1, NMAX + 1.0)
    z2 = math.pi ** 2 / 6 - (1 / k ** 2).sum(); z3 = 1.2020569031595943 - (1 / k ** 3).sum()
    for a in (8, 14):
        nn = np.arange(a, NMAX + 1.0); AA = np.stack([1 / nn, 1 / nn ** 2], 1)
        b, e = np.linalg.lstsq(AA, nn * w[a:] / cth - 1, rcond=None)[0]
        print(f'  with c fixed to that value, window {a}..{NMAX}: d = {GAMMA + (w[1:] / cth - 1 / k).sum() + b * z2 + e * z3:+.3f}')
    d, c = d_of(w, 8)
    for tag, v in (('n>=1', d), ('n>=2', d - w[1] / c), ):
        r = 137.280 + 1.6977 * v
        print(f'{tag}: d = {v:+.3f}  1/alpha = {r:.3f} ({(r-137.036)/0.130:+.1f} sigma)  [if D/a is a length: d + ln kappa = {v + math.log(kap):+.3f}, 1/alpha = {r + 1.6977*math.log(kap):.3f}]')
    print(f'{time.time()-t0:.0f} s')
