# Момент петли по прочтениям и стационарный размер атома (правила: atom_moment_rules_2026-12-08.md)
import math
al = 1/137.035999
mc2_eV = 510998.95
print('Часть 1. Наибольший момент петли, в μ_B (μ = e·v·r/2, окружность)')
for n in (1, 2, 3, 4):
    m3 = (al/n)*(1/al)          # Ч3: r = a0, β = α/n
    m4 = (al/n)*(n*n/al)        # Ч4: r = n² a0, β = α/n
    print(f'  n={n}: Ч3 {m3:.4f}   Ч4 {m4:.4f}')
print('  критерий n = 2: μ_max ≥ 1 →', 'Ч3 проходит' if (al/2)/al >= 1 else 'Ч3 не проходит', '/',
      'Ч4 проходит' if (al/2)*(4/al) >= 1 else 'Ч4 не проходит')
print()
print('Часть 2. Минимум E(A) = β²/2 − α·R_e/A при β·A/R_e = k (A в R_e)')
for k in (1, 2, 3, 4):
    E = lambda A: (k/A)**2/2 - al/A
    # поиск минимума по логарифмической сетке, затем уточнение золотым сечением
    grid = [10**(x/1000) for x in range(0, 6000)]
    A0 = min(grid, key=E)
    lo, hi = A0/1.01, A0*1.01
    g = (math.sqrt(5) - 1)/2
    for _ in range(200):
        a, b = hi - g*(hi - lo), lo + g*(hi - lo)
        if E(a) < E(b): hi = b
        else: lo = a
    A = (lo + hi)/2
    print(f'  k={k}: A = {A*al:.6f}·a0 (k² = {k*k}), β·k/α = {k/A*k/al:.6f}, E = {E(A)*mc2_eV:.4f} эВ (−13,6057/k² = {-al*al/2/k/k*mc2_eV:.4f})')
