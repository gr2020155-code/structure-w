"""Layer counts S(n), M(n) in 3D neighbor structure of eight planes - rules: layers3d_rules_2026-12-05.md.
Run: python -X utf8 -B layers3d.py"""
import math, time, itertools
import numpy as np
GAMMA = 0.5772156649015329
SLOPE = 1.6977

def normals(K, n, g):
    if K == 0:
        v = g.normal(size=(n, 3)); return v / np.linalg.norm(v, axis=1)[:, None]
    phi = (1 + 5 ** 0.5) / 2
    base = {4: [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)],
            6: [(0, 1, phi), (0, 1, -phi), (1, phi, 0), (1, -phi, 0), (phi, 0, 1), (-phi, 0, 1)]}[K]
    b = np.array(base, float); b /= np.linalg.norm(b, axis=1)[:, None]
    q, _ = np.linalg.qr(g.normal(size=(3, 3)))
    return (b @ q)[np.arange(n) % K]

def build(K, n, seed):
    g = np.random.default_rng(seed)
    nv = normals(K, n, g); p = g.uniform(-1, 1, n)
    T = np.array(list(itertools.combinations(range(n), 3)), np.int32)
    keep_T, keep_x = [], []
    for s in range(0, len(T), 400000):
        t = T[s:s + 400000]; A = nv[t]; det = np.linalg.det(A)
        ok = np.abs(det) > 1e-8; t, A = t[ok], A[ok]
        x = np.linalg.solve(A, p[t][:, :, None])[:, :, 0]
        ok = (x ** 2).sum(1) < 1; keep_T.append(t[ok]); keep_x.append(x[ok])
    T = np.concatenate(keep_T); x = np.concatenate(keep_x); V = len(T)
    nbr = np.full((V, 6), -1, np.int64)
    pairs = ((0, 1), (0, 2), (1, 2))
    key = np.concatenate([T[:, i].astype(np.int64) * n + T[:, j] for i, j in pairs])
    vid = np.tile(np.arange(V), 3); slot = np.repeat(np.arange(3), V)
    i = key // n; j = key % n
    direc = np.cross(nv[i], nv[j])
    t = (x[vid] * direc).sum(1)
    o = np.lexsort((t, key)); key, vid, slot = key[o], vid[o], slot[o]
    s = np.nonzero(key[1:] == key[:-1])[0]
    nbr[vid[s], 2 * slot[s] + 1] = vid[s + 1]
    nbr[vid[s + 1], 2 * slot[s + 1]] = vid[s]
    return T, x, nbr

def counts(T, x, nbr, ncent, nmax, seed):
    g = np.random.default_rng(seed)
    near = np.nonzero((x ** 2).sum(1) < 0.12 ** 2)[0]
    cent = g.choice(near, ncent, replace=False)
    S = np.zeros(nmax + 1); M = np.zeros(nmax + 1); worst = 0.0
    seen = np.zeros(len(T), bool)
    for c in cent:
        seen[:] = False; seen[c] = True; front = np.array([c])
        planes = T[c]
        for d in range(1, nmax + 1):
            u = nbr[front].ravel(); u = u[u >= 0]; u = u[~seen[u]]; u = np.unique(u)
            seen[u] = True; front = u
            S[d] += len(u)
            for q in planes: M[d] += (T[u] == q).any(1).sum() / 3
        worst = max(worst, float(np.sqrt((x[front] ** 2).sum(1)).max()))
    return S / ncent, M / ncent, worst

def constant(w, lo, hi):
    n = np.arange(lo, hi + 1.0); y = n * w[lo:hi + 1]
    A = np.stack([np.ones_like(n), 1 / n, 1 / n ** 2], 1)
    a = np.linalg.lstsq(A, y, rcond=None)[0]; c = a[0]; b, e = a[1] / c, a[2] / c
    N = len(w) - 1; k = np.arange(1, N + 1.0)
    z2 = math.pi ** 2 / 6 - (1 / k ** 2).sum(); z3 = 1.2020569031595943 - (1 / k ** 3).sum()
    return GAMMA + (w[1:] / c - 1 / k).sum() + b * z2 + e * z3, c

def report(name, ds, d1s):
    for tag, arr in (('n>=1', np.array(ds)), ('n>=2', np.array(ds) - np.array(d1s))):
        m = arr.mean(); sp = arr.max() - arr.min()
        out = f'  {name:14s} {tag}: d = {m:+.3f} (spread {sp:.3f})'
        for lab, base in (('old step', 137.280), ('branch v', 138.255)):
            v = base + SLOPE * m; dev = (v - 137.036) / 0.130
            out += f' | {lab} {v:.3f} ({dev:+.1f} sigma) {"PASS" if abs(dev) <= 2 else "fail"}'
        print(out, flush=True)

# cubic, exact: S(n) = 4n^2 + 2, plane through O: M(n) = 4n, c = 1
N = 10 ** 6; k = np.arange(1, N + 1.0)
d = float((4 * k / (4 * k * k + 2)).sum() - math.log(N))
report('3 (cubic)', [d], [4 / 6])
NMAX = 34
PLANES = 290   # rules said 240; with 240 the farthest cells reached the edge of the ball (run stopped), so enlarged
for K in (4, 6, 0):
    ds, d1s = [], []; t = time.time()
    for seed in (1, 2, 3):
        T, x, nbr = build(K, PLANES, seed)
        S, M, worst = counts(T, x, nbr, 40, NMAX, seed)
        w = np.zeros(NMAX + 1); w[1:] = M[1:] / S[1:]
        assert worst < 0.97, worst
        for lo in (5, 8, 14):
            d, c = constant(w, lo, NMAX); ds.append(d); d1s.append(w[1] / c)
            print(f'    K={K} seed {seed} window {lo}..{NMAX}: c = {c:.4f}, d = {d:+.3f}', flush=True)
        print(f'    K={K} seed {seed}: cells {len(T)}, S(1..4) = {np.round(S[1:5], 1)}, M(1..4) = {np.round(M[1:5], 1)}, S({NMAX}) = {S[NMAX]:.0f}, farthest {worst:.2f}', flush=True)
    report(f'{K or "all"} directions', ds, d1s)
    print(f'  {time.time()-t:.0f} s', flush=True)
