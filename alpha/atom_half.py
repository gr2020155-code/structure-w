# Как половина электрона входит в момент атома (правила: atom_half_rules_2026-12-08.md)
from fractions import Fraction as F
half = F(1, 2)
data = {1: ({half}, 2), 2: ({half, F(3, 2)}, 8)}

def states(var, k):
    Js = []                       # (J, способ)
    for L in range(1, k + 1):
        ways = 2 if L < k else 1
        if var == 'П1': Js += [(L - half, w) for w in range(ways)]
        if var == 'П2': Js += [(L + half, w) for w in range(ways)]
        if var == 'П3': Js += [(J, 0) for J in (L - half, L + half) if J >= half]
    return Js

for var in ('П1', 'П2', 'П3'):
    ok = True
    for k in (1, 2):
        Js = states(var, k)
        jset = sorted({J for J, _ in Js})
        n = sum(2*J + 1 for J, _ in Js)
        good = set(jset) == data[k][0] and n == data[k][1]
        ok &= good
        print(f'{var} k={k}: J = {", ".join(str(j) for j in jset)}; состояний {n}; данные J = {", ".join(str(j) for j in sorted(data[k][0]))}, мест {data[k][1]} — {"да" if good else "нет"}')
    for k in (3, 4):
        print(f'{var} k={k}: состояний {sum(2*J + 1 for J, _ in states(var, k))}')
    print(f'{var}: {"проходит" if ok else "не проходит"}\n')
