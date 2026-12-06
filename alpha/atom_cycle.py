"""Transition cycle of the toy atom in 2D - rules: atom_cycle_rules_2026-12-06.md.
Run: python -X utf8 -B atom_cycle.py"""
import math, itertools
from collections import deque, defaultdict

LAT = {
 'square4': dict(U=[(1, 0), (-1, 0), (0, 1), (0, -1)], rot=lambda p: (-p[1], p[0]), rotinv=lambda p: (p[1], -p[0]), xy=lambda p: (p[0], p[1])),
 'triangular6': dict(U=[(1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)], rot=lambda p: (-p[1], p[0] + p[1]), rotinv=lambda p: (p[0] + p[1], -p[0]),
                     xy=lambda p: (p[0] + p[1] / 2, p[1] * math.sqrt(3) / 2)),
}

def run(lat, strict):
    L = LAT[lat]; U = L['U']; v0 = (1, 0)
    P = [(k, 0) for k in range(4)]; Pset = set(P); ends = {P[0], P[3]}
    cx, cy = L['xy']((1.5, 0.0)) if lat == 'square4' else L['xy']((1.5, 0.0))
    nbr = lambda a, b: (b[0] - a[0], b[1] - a[1]) in set(U)
    def valid(E):
        if any(p in Pset for p in E): return False
        if strict: return any(nbr(e, q) for e in (E[0], E[2]) for q in ends)
        return any(nbr(e, q) for e in E for q in P)
    def key(E): return tuple(sorted(E))
    # all configurations near the proton
    nodes = {}
    R = 6
    for c in itertools.product(range(-R, R + 1), repeat=2):
        for v in U:
            E = (c, (c[0] + v[0], c[1] + v[1]), (c[0] + 2 * v[0], c[1] + 2 * v[1]))
            if valid(E): nodes[key(E)] = E
    keys = list(nodes); idx = {k: i for i, k in enumerate(keys)}
    def moves(E):
        out = []
        for u in U: out.append(tuple((p[0] + u[0], p[1] + u[1]) for p in E))
        for piv in E:
            for f in (L['rot'], L['rotinv']):
                new = tuple((lambda q: (piv[0] + q[0], piv[1] + q[1]))(f((p[0] - piv[0], p[1] - piv[1]))) for p in E)
                out.append(new)
        return out
    def ang(E):
        x = sum(L['xy'](p)[0] for p in E) / 3 - cx; y = sum(L['xy'](p)[1] for p in E) / 3 - cy
        return math.atan2(y, x)
    adj = defaultdict(list)
    for k in keys:
        E = nodes[k]
        for N2 in moves(E):
            if len(set(N2)) != 3: continue
            k2 = key(N2)
            if k2 in nodes and k2 != k:
                d = ang(N2) - ang(E)
                step = 1 if d < -math.pi else (-1 if d > math.pi else 0)
                adj[idx[k]].append((idx[k2], step))
    n = len(keys)
    # components
    seen = [-1] * n; comps = 0
    for s in range(n):
        if seen[s] >= 0: continue
        q = deque([s]); seen[s] = comps
        while q:
            a = q.popleft()
            for b, _ in adj[a]:
                if seen[b] < 0: seen[b] = comps; q.append(b)
        comps += 1
    # shortest winding-once cycles through each node: BFS in the cover (node, layer in {-1,0,1})
    best = None; cnt_by_L = defaultdict(int); nodes_on = defaultdict(set)
    for s in range(n):
        dist = {(s, 0): 0}; paths = {(s, 0): 1}; q = deque([(s, 0)])
        while q:
            a = q.popleft(); da = dist[a]
            if best is not None and da > best + 4: break
            for b, st in adj[a[0]]:
                nb = (b, a[1] + st)
                if abs(nb[1]) > 1: continue
                if nb not in dist: dist[nb] = da + 1; paths[nb] = paths[a]; q.append(nb)
                elif dist[nb] == da + 1: paths[nb] += paths[a]
        t = (s, 1)
        if t in dist:
            Ls = dist[t]; cnt_by_L[Ls] += paths[t]
            if best is None or Ls < best: best = Ls
    return n, comps, best, cnt_by_L

for lat in ('square4', 'triangular6'):
    for strict in (True, False):
        n, comps, best, cnt = run(lat, strict)
        if best is None: print(f'{lat:12s} {"strict" if strict else "loose ":6s}: configurations {n}, components {comps}, no cycle winding once'); continue
        # every cycle of length L through s is counted from each of its L start points
        res = ', '.join(f'L={Ls}: {cnt[Ls] // Ls if cnt[Ls] % Ls == 0 else cnt[Ls] / Ls:g}' for Ls in sorted(cnt) if Ls <= best + 4)
        print(f'{lat:12s} {"strict" if strict else "loose ":6s}: configurations {n}, components {comps}, shortest winding cycle {best}; cycles by length (one direction): {res}')
print('1D: configurations on a line: electron left or right of the proton -> 2 components, no winding (by construction)')
