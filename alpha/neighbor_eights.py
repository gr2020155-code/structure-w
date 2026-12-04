"""Neighbor structure from positions: P2 (next points along eights) and P1 (all adjacencies equal).
Rules: neighbor_eights_rules_2026-12-04.md.  Run: python -X utf8 -B neighbor_eights.py"""
import math, random, time, sys
import numpy as np
from collections import deque
src = open('pi_count.py', encoding='utf-8').read()
exec(src[src.index('def bfs'):src.index('def roundness')])

def arrangement(K, nlines, D, seed):
    g = np.random.default_rng(seed)
    if K == 0: phi = g.uniform(0, math.pi, nlines)
    else: phi = (np.arange(nlines) % K) * math.pi / K + 0.1234     # common tilt
    p = g.uniform(-D, D, nlines)
    nx, ny = -np.sin(phi), np.cos(phi)                              # line: n.x = p
    I, J = np.triu_indices(nlines, 1)
    det = nx[I] * ny[J] - ny[I] * nx[J]
    ok = np.abs(det) > 1e-9; I, J, det = I[ok], J[ok], det[ok]
    x = (p[I] * ny[J] - ny[I] * p[J]) / det; y = (nx[I] * p[J] - p[I] * nx[J]) / det
    ok = x * x + y * y < D * D; I, J, x, y = I[ok], J[ok], x[ok], y[ok]
    n = len(x); v = np.arange(n)
    line = np.concatenate([I, J]); vid = np.concatenate([v, v])
    t = x[vid] * np.cos(phi[line]) + y[vid] * np.sin(phi[line])
    o = np.lexsort((t, line)); line, vid = line[o], vid[o]
    same = line[1:] == line[:-1]
    adj = [[] for _ in range(n)]
    for a, b in zip(vid[:-1][same].tolist(), vid[1:][same].tolist()):
        adj[a].append(b); adj[b].append(a)
    xy = np.stack([x, y], 1); c = int(np.argmin((xy ** 2).sum(1)))
    return xy - xy[c], adj, c

def pik(K):
    if K == 0: return math.pi
    a = math.pi / (2 * K)
    return 2 * K * (math.tan(a) if K % 2 == 0 else math.sin(a))

RS = [25, 50, 100, 200]
D = 1.0
for K in (2, 3, 4, 6, 12, 0):
    t = time.time(); res = {}; nlines = 1200
    for seed in (1, 2, 3):
        while True:
            xy, adj, c = arrangement(K, nlines, D, seed)
            d = bfs(adj, c, 10**9)
            r = np.sqrt(((xy + 0) ** 2).sum(1)); da = np.array(d)
            edge = int(da[(r > 0.93 * D) & (da >= 0)].min())
            if edge > 242: break
            nlines = int(nlines * 1.15)
        for R in RS:
            for tag, w in (('w=R/10', max(3, round(R / 10))), ('w=R/5', round(R / 5)), ('w=3', 3)):
                if R + w >= edge: continue
                b = shortest_loop(adj, xy, d, R, w)
                res.setdefault((R, tag), []).append(b[0] / (2 * b[1]))
        print(f'  K={K} seed {seed}: lines {nlines}, cells {len(adj)}, edge d = {edge}', flush=True)
    print(f'== K={K or "all different"}: predicted pi_K = {pik(K):.4f}')
    for k, v in res.items():
        print(f'  R={k[0]:3d} {k[1]:7s}: pi = {np.mean(v):.4f}  ({(np.mean(v)/pik(K)-1)*100:+.2f} % of pi_K; n {len(v)})')
    print(f'  {time.time()-t:.0f} s', flush=True)

print('== P1: all adjacencies equal (random edge flips on a torus)')
def torus(L, per_edge, seed):
    rng = random.Random(seed)
    N = L * L; adj = [set() for _ in range(N)]
    for i in range(L):
        for j in range(L):
            a = i * L + j
            for b in (((i + 1) % L) * L + j, i * L + (j + 1) % L, ((i + 1) % L) * L + (j + 1) % L):
                adj[a].add(b); adj[b].add(a)
    edges = [(a, b) for a in range(N) for b in adj[a] if a < b]
    # faces tracked as the two opposite vertices of every edge
    opp = {frozenset(e): set(adj[e[0]] & adj[e[1]]) for e in edges}
    assert all(len(s) == 2 for s in opp.values())
    done = 0; need = per_edge * len(edges)
    for _ in range(need * 3):
        if done >= need: break
        k = rng.randrange(len(edges)); a, b = edges[k]
        c, d = opp[frozenset((a, b))]
        if d in adj[c] or len(adj[a]) <= 3 or len(adj[b]) <= 3: continue
        for u, v, old, new in ((a, c, b, d), (a, d, b, c), (b, c, a, d), (b, d, a, c)):
            s = opp[frozenset((u, v))]; s.remove(old); s.add(new)
        del opp[frozenset((a, b))]; opp[frozenset((c, d))] = {a, b}
        adj[a].discard(b); adj[b].discard(a); adj[c].add(d); adj[d].add(c)
        edges[k] = (c, d); done += 1
    return [list(s) for s in adj], done / need

def meandist(adj, seed):
    rng = random.Random(seed); s = []
    for o in rng.sample(range(len(adj)), 40):
        d = bfs(adj, o, 10**9); assert min(d) >= 0; s.append(sum(d) / len(d))
    return sum(s) / len(s)

for per in (0, 50):
    Ls = (50, 100, 200); md = []
    for L in Ls:
        t = time.time(); adj, frac = torus(L, per, 7); md.append(meandist(adj, 1))
        print(f'  flips/edge {per}, N={L*L}: done {frac:.2f}, mean steps {md[-1]:.2f}, {time.time()-t:.0f} s', flush=True)
    N = np.log([L * L for L in Ls]); e = np.polyfit(N, np.log(md), 1)[0]
    print(f'  flips/edge {per}: e = {e:.3f}  (local: {math.log(md[1]/md[0])/math.log(4):.3f}, {math.log(md[2]/md[1])/math.log(4):.3f})')
