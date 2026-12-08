# Места на уровне атома и тонкая структура (правила: atom_places_rules_2026-12-08.md)
import numpy as np
from fractions import Fraction as F

print('Часть 1. Состояния на уровне k (подуровни L = 1 … k)')
data = {1: 2, 2: 8, 3: 18, 4: 32}
rows = {}
for k in range(1, 5):
    v1 = v2 = v3 = v4 = 0
    for L in range(1, k + 1):
        ways = 2 if L < k else 1
        whole = [m for m in range(-L, L + 1)]                       # |m| ≤ L, целые
        half = [F(2*j + 1, 2) for j in range(-L, L)]                # |m| ≤ L − ½, полуцелые
        assert len(whole) == 2*L + 1 and len(half) == 2*L and max(half) == F(2*L - 1, 2)
        v1 += len(whole); v2 += ways*len(whole); v3 += len(half); v4 += ways*len(half)
    rows[k] = (v1, v2, v3, v4)
    print(f'  k={k}: подуровней {k};  В1 {v1} (×2: {2*v1})  В2 {v2} (×2: {2*v2})  В3 {v3}  В4 {v4}   данные {data[k]}')
for i, name in enumerate(['В1', 'В2', 'В3', 'В4']):
    ok = all(rows[k][i] == data[k] for k in rows)
    ok2 = all(2*rows[k][i] == data[k] for k in rows) if i < 2 else False
    print(f'  {name}: ' + ('совпадает' if ok else ('совпадает удвоенный' if ok2 else 'не совпадает')))
print()

al = 1/137.035999
mc2 = 510998.95          # эВ
h_eVs = 4.135667696e-15
g, w = np.polynomial.legendre.leggauss(400)
th = 0.5*np.pi*(g + 1); wt = 0.5*np.pi*w

def radial_action(b, L):
    # единицы ħ = c = m = 1; E = 1 − b; p_r² = (E + α/r)² − 1 − L²/r²
    E = 1 - b; s = b*(2 - b)
    D = E*E*al*al - s*(L*L - al*al)
    if D <= 0: return 0.0
    c = E*al/s; d = np.sqrt(D)/s
    r = c - d*np.cos(th)
    pr = np.sqrt(s)*d*np.sin(th)/r            # √((r − r1)(r2 − r))·√s/r
    return 2*np.sum(pr*d*np.sin(th)*wt)       # ∮ p_r dr = 2 ∫ p_r dr

def level(n_r, L):
    b_hi = 1 - np.sqrt(1 - al*al/(L*L))       # окружность (фаза по расстоянию 0)
    if n_r == 0: return b_hi
    lo, hi = 1e-12, b_hi
    for _ in range(300):
        mid = 0.5*(lo + hi)
        if radial_action(mid, L) > 2*np.pi*n_r: lo = mid
        else: hi = mid
    return 0.5*(lo + hi)

print('Часть 2. Энергии подуровней (энергия связи, эВ; без поправки на массу протона)')
for k in range(1, 4):
    es = []
    for L in range(1, k + 1):
        b = level(k - L, L)
        es.append(b*mc2)
        print(f'  k={k}, L={L}: {b*mc2:.9f} эВ   (13,6057/k² = {al*al/2/k/k*mc2:.9f})')
    print(f'  k={k}: разных энергий {len(set(round(e, 12) for e in es))}')
b1 = level(1, 1); b2 = level(0, 2)
dE = (b1 - b2)*mc2
f = dE/h_eVs/1e6
print(f'  k=2: E(L=2) − E(L=1) = {dE:.6e} эВ = {f:.2f} МГц;  данные 2P3/2 − 2P1/2 = 10969,13 МГц;  отличие {(f/10969.13 - 1)*100:+.3f} %')
