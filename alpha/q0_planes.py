"""q0 (side alternation, as in R-52/R-76) on the neighbor structure of eight planes - rules: q0_planes_rules_2026-12-05.md.
Run: python -X utf8 -B q0_planes.py"""
import math, itertools
import numpy as np
src = open('layers3d.py', encoding='utf-8').read()
exec(src[:src.index('def counts')])

def alternate(Nrm, rng, T=60):
    """Nrm: (m, 3, 3) unit normals of the three planes at each end. Bonds 0..5: line = bond // 2, line l lies in the
    two planes other than l."""
    m = len(Nrm); row = np.arange(m)
    pairs = np.array([(1, 2), (0, 2), (0, 1)])
    prev_b = np.full(m, -1); prev_n = None; res = []
    for t in range(T):
        if t == 0: b = rng.integers(0, 6, m)
        else:
            b = rng.integers(0, 5, m); b = b + (b >= prev_b)
        pl = pairs[b // 2]
        opt = np.stack([Nrm[row, pl[:, 0]], Nrm[row, pl[:, 1]]], 1)
        opt = np.concatenate([opt, -opt], 1)                       # (m, 4, 3)
        if prev_n is None: k = rng.integers(0, 4, m)
        else: k = np.argmin((opt * prev_n[:, None, :]).sum(2) + 1e-12 * rng.random((m, 4)), 1)
        n = opt[row, k]
        if prev_n is not None: res.append((1 + (n * prev_n).sum(1)) / 2)
        prev_n = n; prev_b = b
    r = np.array(res)
    return r.mean(), r.mean(0).std(ddof=1) / math.sqrt(m)

def from_arrangement(K, seed):
    rng = np.random.default_rng(seed)
    nv = normals(K, 290, np.random.default_rng(seed))
    T, x, nbr = build(K, 290, seed)
    inner = np.nonzero((x ** 2).sum(1) < 0.5 ** 2)[0]
    ends = rng.choice(inner, 3000, replace=False)
    return alternate(nv[T[ends]], rng)

def report(name, q, se):
    out = f'{name:22s} q0 = {q:.5f} +- {se:.5f}'
    for tag, rest in (('n>=2', 70.932), ('n>=1', 72.440)):
        v = rest + 1 / q ** 2; err = math.sqrt(0.121 ** 2 + 0.026 ** 2 + (2 / q ** 3 * se) ** 2); dev = (v - 137.036) / err
        out += f' | {tag}: 1/alpha = {v:.3f} +- {err:.3f} ({dev:+.1f} sigma) {"PASS" if abs(dev) <= 2 else "fail"}'
    print(out, flush=True)

report('3 (cubic)', *alternate(np.tile(np.eye(3), (3000, 1, 1)), np.random.default_rng(1)))
for K in (4, 6, 0):
    v = []
    for seed in range(201, 209):
        q, se = from_arrangement(K, seed); v.append(q); print(f'   K={K} seed {seed}: q0 = {q:.5f} +- {se:.5f}', flush=True)
    v = np.array(v); report(f'{K or "all"} directions', v.mean(), v.std(ddof=1) / math.sqrt(len(v)))

# check: vertex triples drawn directly with weight |det|
rng = np.random.default_rng(7); got = []; vals = []; ses = []
for chunk in range(20):
    have = []
    while sum(len(h) for h in have) < 100000:
        a = rng.normal(size=(400000, 3, 3)); a /= np.linalg.norm(a, axis=2)[:, :, None]
        have.append(a[rng.random(400000) < np.abs(np.linalg.det(a))])
    q, se = alternate(np.concatenate(have)[:100000], rng); vals.append(q)
vals = np.array(vals); report('all, direct triples', vals.mean(), vals.std(ddof=1) / math.sqrt(len(vals)))
