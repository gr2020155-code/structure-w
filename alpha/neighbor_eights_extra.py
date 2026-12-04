"""Added after the first run (disclosed): (a) P1 part (first run stopped on a division by zero at 0 flips);
(b) shape of the shell d = 200 against the predicted 2K-gon; (c) chain tie break: among equally short chains
take the innermost one (smallest sum of d) - the rules did not say which; this also rechecks R-179.
Run: python -X utf8 -B neighbor_eights_extra.py"""
import math, random, time, sys
import numpy as np
from collections import deque
main = open('neighbor_eights.py', encoding='utf-8').read()
exec(main[:main.index('RS = [25')])
exec(main[main.index("def torus"):main.index("for per in (0, 50):")].replace('done / need', 'done / max(need, 1)'))
inner = open('pi_count.py', encoding='utf-8').read()
exec(inner[inner.index('def lattice'):inner.index('def bfs')])

print('== P1: all adjacencies equal (random edge flips on a torus)', flush=True)
for per in (() if 'rest' in sys.argv else (0, 50)):
    Ls = (50, 100, 200); md = []
    for L in Ls:
        t = time.time(); adj, frac = torus(L, per, 7); md.append(meandist(adj, 1))
        print(f'  flips/edge {per}, N={L*L}: done {frac:.2f}, mean steps {md[-1]:.2f}, {time.time()-t:.0f} s', flush=True)
    N = np.log([L * L for L in Ls]); e = np.polyfit(N, np.log(md), 1)[0]
    print(f'  flips/edge {per}: e = {e:.3f}  (local: {math.log(md[1]/md[0])/math.log(4):.3f}, {math.log(md[2]/md[1])/math.log(4):.3f})', flush=True)

def inner_loop(adj, xy, d, R, w):
    ring = [v for v in range(len(adj)) if R <= d[v] <= R + w]; inring = set(ring)
    def cross(a, b):
        xa, ya = xy[a]; xb, yb = xy[b]; ua, ub = ya > 1e-7, yb > 1e-7
        if ua == ub: return 0
        if xa + (xb - xa) * (1e-7 - ya) / (yb - ya) <= 0: return 0
        return 1 if ub else -1
    nbr = {v: [(u, cross(v, u)) for u in adj[v] if u in inring] for v in ring}
    best = None
    for s in (v for v in ring if xy[v][1] > 1e-7 and any(c for _, c in nbr[v])):
        lev = {(s, 0): 0}; tot = {(s, 0): d[s]}; front = [(s, 0)]; L = 0
        while front and not (best and L + 1 > best[0]):
            L += 1; new = []; hit = None
            for node in front:
                v, lay = node
                for u, c in nbr[v]:
                    k = (u, lay + c)
                    if abs(k[1]) > 1: continue
                    if u == s and k[1] != 0:
                        if hit is None or tot[node] < hit: hit = tot[node]
                        continue
                    if k not in lev: lev[k] = L; tot[k] = tot[node] + d[u]; new.append(k)
                    elif lev[k] == L and tot[node] + d[u] < tot[k]: tot[k] = tot[node] + d[u]
            if hit is not None:
                if best is None or (L, hit) < best: best = (L, hit)
                break
            front = new
    return best[0] / (2 * best[1] / best[0])

print('== P2: shell shape at d = 200 (radius along line directions / radius between them) and innermost chains', flush=True)
for K in (2, 3, 4, 6, 12, 0):
    rr = []; res = {}
    for seed in (1, 2, 3):
        nlines = 1200
        while True:
            xy, adj, c = arrangement(K, nlines, 1.0, seed); d = bfs(adj, c, 10**9)
            da = np.array(d); r = np.hypot(xy[:, 0], xy[:, 1])
            edge = int(da[(r > 0.93) & (da >= 0)].min())
            if edge > 242: break
            nlines = int(nlines * 1.15)
        q = xy[da == 200]; sector = math.pi / K if K else math.pi / 6
        ph = (np.arctan2(q[:, 1], q[:, 0]) - 0.1234) % sector / sector      # 0 = along a line direction
        rad = np.hypot(q[:, 0], q[:, 1])
        rr.append(rad[(ph < 0.15) | (ph > 0.85)].mean() / rad[(ph > 0.35) & (ph < 0.65)].mean())
        for R in (100, 200):
            res.setdefault(R, []).append(inner_loop(adj, xy, d, R, round(R / 10)))
    want = 1.0
    if K:   # regular 2K-gon: mean radius in the same angle bins
        a = math.pi / K
        rho = lambda f: math.cos(a / 2) / np.cos((f % 1) * a - a / 2)
        f = np.linspace(0, 1, 2000)
        want = rho(f[(f < 0.15) | (f > 0.85)]).mean() / rho(f[(f > 0.35) & (f < 0.65)]).mean()
    p = pik(K)
    print(f'  K={K or "all"}: shape {np.mean(rr):.4f} (predicted {want:.4f});  innermost chain pi: ' +
          '; '.join(f'R={R}: {np.mean(v):.4f} ({(np.mean(v)/p-1)*100:+.2f} % of {p:.4f})' for R, v in res.items()), flush=True)

print('== recheck of R-179 with innermost chains, w = R/10', flush=True)
for name, kind, half in (('squares 4', 'K4', 240), ('hexagons', 'H', 260), ('random diagonals', 'KD', 300), ('flipped 20 %', 'HF', 330), ('random cells', 'D', 350)):
    res = {}
    for seed in ([0] if kind in ('K4', 'H') else [1, 2, 3, 4, 5]):
        if kind == 'D':
            from scipy.spatial import Delaunay
            g = np.random.default_rng(seed); p = g.uniform(-half, half, (g.poisson((2*half)**2), 2))
            ind, nb = Delaunay(p).vertex_neighbor_vertices
            adj = [nb[ind[i]:ind[i+1]].tolist() for i in range(len(p))]; xy = p; c = int(np.argmin((p**2).sum(1)))
        else: xy, adj, c = lattice(kind, half, seed)
        xy = xy - xy[c]; d = bfs(adj, c, 10**9)
        for R in (50, 100, 200): res.setdefault(R, []).append(inner_loop(adj, xy, d, R, round(R / 10)))
    print(f'  {name:17s}: ' + '; '.join(f'R={R}: {np.mean(v):.4f}' for R, v in res.items()), flush=True)
