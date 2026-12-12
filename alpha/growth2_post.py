"""ПОСЛЕ СЧЁТА Р-228 (не проверка): насколько прочно улучшение варианта (б) на SPARC и сколько не хватает карликам.
Аргументы те же, что у growth2_count.py."""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, 'growth2_count.py'), encoding='utf-8').read().split("\nprint('\\n== Вариант (а)")[0]
exec(compile(src.replace('os.path.dirname(os.path.abspath(__file__))', repr(HERE)), 'growth2_count.py', 'exec'))

X = 10 ** np.linspace(-6, 10, 20001)


def tab_from(yX):  # y(X) монотонно -> таблица log X(log y)
    return np.interp(LY, np.log10(yX), np.log10(X))


T_S = tab_from(X * X / (1 + X))                       # «простая» кривая MOND: μ = x/(1+x)
yy = 10 ** LY; T_M = np.log10(yy / (-np.expm1(-np.sqrt(yy))))  # эмпирическая кривая McGaugh и др. 2016
TB = table(0.19)


def pergal(B, T, mask=None, floor=0.0):
    a = accel(gbar, B, T); Vm = np.sqrt(a * R[:, None] * KPC) / KMS
    s2 = eV ** 2 + (floor * V) ** 2
    S = np.add.reduceat((V[:, None] - Vm) ** 2 / s2[:, None], starts, axis=0) + PRIOR[None, :]
    c = S.min(axis=1)
    return c if mask is None else c[mask]


def best(T, mask=None, floor=0.0, ns=np.linspace(3, 14, 111)):
    c = [pergal(ASTAR / n, T, mask, floor).sum() for n in ns]; i = int(np.argmin(c)); return ns[i], c[i]


npts = np.diff(np.r_[starts, len(R)])
Q1 = np.array([T1[g]['Q'] == 1 for g in names]); I45 = np.array([T1[g]['Inc'] >= 45 for g in names])
for title, mask, fl in (('все', np.ones(len(names), bool), 0.0), ('+3 % V к ошибке', np.ones(len(names), bool), 0.03), ('Q = 1', Q1, 0.0), ('наклон ≥ 45°', I45, 0.0)):
    nu_n = npts[mask].sum() - mask.sum() - 1
    n0, c0 = best(TE, mask, fl); nu = c0 / nu_n; line = f'{title}: E n={n0:.2f} χ²_ν={nu:.2f}'
    for nm, T in (('(б) N₀=0,19', TB), ('простая', T_S), ('McGaugh', T_M)):
        n1, c1 = best(T, mask, fl); line += f'; {nm}: n={n1:.2f} Δ={(c1 - c0) / nu:+.0f} ({100 * (c1 / c0 - 1):+.1f} %)'
    print(line)
    cs = [(N0,) + best(table(N0), mask, fl, np.linspace(5, 11, 61)) for N0 in (0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5)]
    b = min(cs, key=lambda t: t[2]); print(f'    своё N₀: {b[0]:.2f}, n={b[1]:.2f}, Δ={(b[2] - c0) / nu:+.0f}')

cE_g = pergal(ASTAR / 6.0, TE); cB_g = pergal(ASTAR / 8.05, TB); d = cB_g - cE_g; o = np.argsort(d)
print(f'\nГалактик, где (б) лучше E: {(d < 0).sum()} из {len(d)}; сумма Δχ² {d.sum():.0f}')
print('наибольший вклад:', ', '.join(f'{names[i]} {d[i]:.0f}' for i in o[:6]), '| против:', ', '.join(f'{names[i]} {d[i]:+.0f}' for i in o[-4:]))
for k in (5, 10):
    m = np.ones(len(d), bool); m[o[:k]] = False
    n0, c0 = best(TE, m); n1, c1 = best(TB, m); nu = c0 / (npts[m].sum() - m.sum() - 1)
    print(f'без {k} самых выигравших: Δ = {(c1 - c0) / nu:+.0f} (E n={n0:.2f}, (б) n={n1:.2f})')

print('\nКарлики: медиана r при законе (б) N₀=0,19, n=8,05 и разных Υ')
data, _ = sc.load(LV)
br = [x for x in data['sat'] if x['MV'] <= -7.67]
for ups in (2.0, 2.25, 2.5, 3.0):
    line = f'  Υ = {ups}:'
    for nm, objs in (('яркие', br), ('одиночные', data['field'])):
        for key, T, B in (('E', TE, ASTAR / 6), ('б', TB, ASTAR / 8.05)):
            r = []; w = []
            for x in objs:
                aN = sc.predict(x, 'N', ups=ups)[2]; r12 = 4 / 3 * x['Re'] * PC
                sg = np.sqrt(accel(np.array([aN]), B, T)[0] * r12 / 3) / 1e3
                r.append(np.log10(x['s'] / sg)); w.append(1 / ((x['es'] / (x['s'] * np.log(10))) ** 2 + 0.0025))
            r = np.array(r); line += f' {nm} {key} {np.median(r):+.3f} (χ² {np.sum(np.array(w) * r * r):.0f});'
    print(line)
print('\nПары звёзд, полоса B2 (5–8 тыс. а.е.): данные 0,961 ± 0,033 (и 0,036 системных); (б) 1,105 -> ', round((1.105 - 0.961) / np.hypot(0.033, 0.036), 1), 'σ; закон E с полем Галактики 1,040 ->', round((1.040 - 0.961) / np.hypot(0.033, 0.036), 1), 'σ')
