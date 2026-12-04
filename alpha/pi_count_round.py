"""Added after the main run (not in the rules): roundness of the shell d = 100, radii averaged over seeds first,
then folded by 60 degrees (six directions of the triangular lattice).  Run: python -X utf8 -B pi_count_round.py"""
import math, numpy as np
src = open('pi_count.py', encoding='utf-8').read()
exec(src.split("RS = [1, 5")[0].replace("import sys\n", ""))
for name, kind, half, seeds in (('hex', 'H', 140, [0]), ('flipped (ShP)', 'HF', 140, [1, 2, 3, 4, 5]), ('random cells (D)', 'D', 180, [1, 2, 3, 4, 5])):
    s6 = np.zeros(6); n6 = np.zeros(6)
    for seed in seeds:
        xy, adj, c = delaunay(half, seed) if kind == 'D' else lattice(kind, half, seed)
        xy = xy - xy[c]; d = np.array(bfs(adj, c, 101))
        q = xy[d == 100]
        k = ((np.degrees(np.arctan2(q[:, 1], q[:, 0])) + 5) % 60 // 10).astype(int)
        r = np.hypot(q[:, 0], q[:, 1])
        for i in range(6): s6[i] += r[k == i].sum(); n6[i] += (k == i).sum()
    m = s6 / n6
    print(f'{name:18s} radius by direction mod 60 deg: ' + ' '.join(f'{v:.1f}' for v in m) + f'   max/min = {m.max()/m.min():.3f}')
