"""Contact configurations of proton (4 points) and electron (3 points) - rules: atom_configs_rules_2026-12-06.md.
Run: python -X utf8 -B atom_configs.py"""
import itertools
import numpy as np

def unit_vectors(name):
    if name == 'line1D': return [(1,), (-1,)]
    if name == 'square4': return [(1, 0), (-1, 0), (0, 1), (0, -1)]
    if name == 'square8': return [v for v in itertools.product((-1, 0, 1), repeat=2) if v != (0, 0)]
    if name == 'cubic6': return [tuple(s * (i == j) for j in range(3)) for i in range(3) for s in (1, -1)]
    if name == 'cubic26': return [v for v in itertools.product((-1, 0, 1), repeat=3) if v != (0, 0, 0)]
    if name == 'bcc8': return list(itertools.product((-1, 1), repeat=3))
    if name == 'fcc12': return [v for v in itertools.product((-1, 0, 1), repeat=3) if sorted(map(abs, v)) == [0, 1, 1]]
    if name == 'triangular6':  # axial coordinates (a, b)
        return [(1, 0), (-1, 0), (0, 1), (0, -1), (1, -1), (-1, 1)]
    raise ValueError(name)

def add(a, b, k=1): return tuple(x + k * y for x, y in zip(a, b))

def count(name, any_point=False):
    U = unit_vectors(name); d = len(U[0]); zero = (0,) * d
    # proton along the first unit vector (the count does not depend on this choice for these symmetric lattices)
    v0 = U[0]; P = [add(zero, v0, k) for k in range(4)]
    ends = [P[0], P[3]]
    contact_points = P if any_point else ends
    placements = set()
    for e in contact_points:
        for u in U:
            c = add(e, u)
            if c in P: continue
            for v in U:
                E = [c, add(c, v), add(c, v, 2)]
                if any(x in P for x in E): continue
                placements.add((c, v))
    return len(placements)

print(f'{"neighborhood":14s} dim  ends only   any proton point')
for name in ('line1D', 'square4', 'square8', 'triangular6', 'cubic6', 'bcc8', 'fcc12', 'cubic26'):
    d = len(unit_vectors(name)[0])
    print(f'{name:14s} {d}D   {count(name):9d}   {count(name, True):9d}')
