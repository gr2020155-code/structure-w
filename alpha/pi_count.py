"""pi from neighbor step counts - rules: pi_count_rules_2026-12-04.md.
Run: python -X utf8 -B pi_count.py   (numpy, scipy only for the control case D)"""
import math, random, time
import numpy as np
from collections import deque

def lattice(kind, half, seed):
    rng = random.Random(seed)
    pts, idx = [], {}
    if kind in ('K4', 'K8', 'KD'):
        for i in range(-half, half + 1):
            for j in range(-half, half + 1):
                idx[i, j] = len(pts); pts.append((i, j))
    else:                                   # hex / triangular lattice
        n = int(half * 1.8)
        for j in range(-int(half / 0.866) - 1, int(half / 0.866) + 2):
            for i in range(-n, n + 1):
                x = i + j / 2; y = j * math.sqrt(3) / 2
                if abs(x) <= half and abs(y) <= half:
                    idx[i, j] = len(pts); pts.append((x, y))
    adj = [set() for _ in pts]
    def link(a, b):
        if a in idx and b in idx:
            adj[idx[a]].add(idx[b]); adj[idx[b]].add(idx[a])
    for (i, j) in idx:
        link((i, j), (i + 1, j)); link((i, j), (i, j + 1))
        if kind == 'K8': link((i, j), (i + 1, j + 1)); link((i + 1, j), (i, j + 1))
        if kind == 'KD':
            if rng.random() < 0.5: link((i, j), (i + 1, j + 1))
            else: link((i + 1, j), (i, j + 1))
        if kind in ('H', 'HF'): link((i + 1, j), (i, j + 1))
    if kind == 'HF':                        # random edge flips, 20 % of edges
        edges = [(a, b) for a in range(len(pts)) for b in adj[a] if a < b]
        need = len(edges) // 5; done = 0; tries = 0
        while done < need and tries < 20 * need:
            tries += 1
            k = rng.randrange(len(edges)); a, b = edges[k]
            com = adj[a] & adj[b]
            if len(com) != 2 or len(adj[a]) <= 4 or len(adj[b]) <= 4: continue
            c, d = com
            if d in adj[c]: continue
            # keep edges short (needed only to tell whether a chain goes around O)
            if math.dist(pts[c], pts[d]) > 4: continue
            adj[a].discard(b); adj[b].discard(a); adj[c].add(d); adj[d].add(c)
            edges[k] = (c, d); done += 1
    return np.array(pts, float), [list(s) for s in adj], idx[0, 0]

def delaunay(half, seed):
    from scipy.spatial import Delaunay
    g = np.random.default_rng(seed)
    n = g.poisson((2 * half) ** 2)
    p = g.uniform(-half, half, (n, 2))
    tri = Delaunay(p)
    ind, nb = tri.vertex_neighbor_vertices
    adj = [nb[ind[i]:ind[i + 1]].tolist() for i in range(len(p))]
    c = int(np.argmin((p ** 2).sum(1)))
    return p, adj, c

def bfs(adj, src, limit):
    d = [-1] * len(adj); d[src] = 0; q = deque([src])
    while q:
        v = q.popleft()
        if d[v] >= limit: continue
        for u in adj[v]:
            if d[u] < 0: d[u] = d[v] + 1; q.append(u)
    return d

def shortest_loop(adj, xy, d, R, w):
    ring = [v for v in range(len(adj)) if R <= d[v] <= R + w]
    inring = set(ring)
    def cross(a, b):
        xa, ya = xy[a]; xb, yb = xy[b]
        ua, ub = ya > 1e-7, yb > 1e-7
        if ua == ub: return 0
        x = xa + (xb - xa) * (1e-7 - ya) / (yb - ya)
        if x <= 0: return 0
        return 1 if ub else -1
    nbr = {v: [(u, cross(v, u)) for u in adj[v] if u in inring] for v in ring}
    starts = [v for v in ring if xy[v][1] > 1e-7 and any(c for _, c in nbr[v])]
    best = None
    for s in starts:
        par = {(s, 0): None}; q = deque([((s, 0), 0)])
        while q:
            node, L = q.popleft()
            if best and L + 1 >= best[0]: break
            v, lay = node; hit = None
            for u, c in nbr[v]:
                nl = lay + c
                if abs(nl) > 1 or (u, nl) in par: continue
                par[u, nl] = node
                if u == s and nl != 0: hit = (u, nl); break
                q.append(((u, nl), L + 1))
            if hit:
                path = []; x = par[hit]
                while x is not None: path.append(x[0]); x = par[x]
                best = (L + 1, sum(d[v] for v in path) / len(path))
                break
    return best

def roundness(xy, d, c, R):
    shell = np.array([v for v in range(len(d)) if d[v] == R])
    q = xy[shell] - xy[c]
    ang = ((np.arctan2(q[:, 1], q[:, 0]) + math.pi) / (2 * math.pi) * 24).astype(int) % 24
    r = np.hypot(q[:, 0], q[:, 1])
    m = [r[ang == k].mean() for k in range(24) if (ang == k).any()]
    return max(m) / min(m)

import sys
RS = [1, 5, 25, 50, 100, 200]
EXTRA = 'extra' in sys.argv      # extra width w = R/5, added after the main run (not in the rules)
ONLY_D = 'control' in sys.argv
cases = [('K4', 'K4', 240, [0]), ('K8', 'K8', 240, [0]), ('Ш (hex)', 'H', 260, [0]),
         ('КД', 'KD', 300, [1, 2, 3, 4, 5]), ('ШП', 'HF', 330, [1, 2, 3, 4, 5]),
         ('Д (контроль)', 'D', 350, [1, 2, 3, 4, 5])]
for name, kind, half, seeds in cases:
    if ONLY_D and kind != 'D': continue
    if EXTRA and kind not in ('HF', 'D'): continue
    t = time.time(); res = {}; growth = []; rnd = []
    for seed in seeds:
        xy, adj, c = delaunay(half, seed) if kind == 'D' else lattice(kind, half, seed)
        xy = xy - xy[c]
        d = bfs(adj, c, 10**9)
        edge = min(d[v] for v in range(len(adj)) if np.abs(xy[v]).max() > half - 12)
        for R in RS:
            ws = [('w0', 0)] if R == 1 else [('main', max(3, round(R / 10))), ('w3', 3)]
            if EXTRA: ws = [('w/5', round(R / 5))] if R >= 25 else []
            for tag, w in ws:
                assert R + w < edge or R + w <= 2, (name, R, w, edge)
                b = shortest_loop(adj, xy, d, R, w)
                res.setdefault((R, tag), []).append(None if b is None else b[0] / (2 * b[1]))
        da = np.array(d)
        growth.append(((da >= 0) & (da <= 200)).sum() / ((da >= 0) & (da <= 100)).sum()
                      if edge > 200 else float('nan'))
        rnd.append(roundness(xy, d, c, 100))
        print(f'  {name} seed {seed}: edge d = {edge}', flush=True)
    print(f'== {name}')
    for k, v in res.items():
        good = [x for x in v if x is not None]
        if not good: print(f'  R={k[0]:3d} {k[1]:4s}: no chain'); continue
        print(f'  R={k[0]:3d} {k[1]:4s}: pi = {np.mean(good):.4f}  (min {min(good):.4f}, max {max(good):.4f}, n {len(good)}/{len(v)})')
    print(f'  N(200)/N(100) = {np.mean(growth):.3f}; roundness max/min at R=100: {np.mean(rnd):.3f}; {time.time()-t:.0f} s', flush=True)

if EXTRA: sys.exit()

# R = 1 on random cells, many centres (seed 1)
xy, adj, c = delaunay(100, 11)
inner = [v for v in range(len(adj)) if np.abs(xy[v]).max() < 90]
random.seed(1); sample = random.sample(inner, 2000)
ks, ls = [], []
for o in sample:
    xs = xy - xy[o]
    d = {o: 0}
    for u in adj[o]: d[u] = 1
    class Dm(dict):
        def __missing__(self, k): return 99
    dm = Dm(d); ring = list(adj[o])
    inring = set(ring)
    sub = {v: [u for u in adj[v] if u in inring] for v in ring}
    ang = {v: math.atan2(xs[v][1], xs[v][0]) for v in ring}
    def turn(a, b): 
        t = ang[b] - ang[a]
        return (t + math.pi) % (2 * math.pi) - math.pi
    best = 10**9
    for s in ring:
        q = deque([((s, 0.0), 0)]); seen = {(s, 0)}
        while q:
            (v, th), L = q.popleft()
            if L + 1 >= best: break
            for u in sub[v]:
                th2 = th + turn(v, u); key = (u, round(th2 / (2 * math.pi) - turn(s, u) / (2 * math.pi)))
                if u == s and abs(abs(th2) - 2 * math.pi) < 1e-6: best = L + 1; q.clear(); break
                if abs(th2) < 2 * math.pi + math.pi and key not in seen: seen.add(key); q.append(((u, th2), L + 1))
    ks.append(len(ring)); ls.append(best)
ok = [l for l in ls if l < 10**9]
print(f'== D, R=1, 2000 centres: mean neighbors k = {np.mean(ks):.3f} (k/2 = {np.mean(ks)/2:.3f}); shortest chain pi = {np.mean(ok)/2:.3f} (n {len(ok)}); share with shortcut: {np.mean([l<k for l,k in zip(ls,ks)]):.3f}')
