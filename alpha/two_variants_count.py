# Правила: two_variants_rules_2026-12-12.md (коммит 9e281c7)
import numpy as np
from math import exp, log, pi
me, sT, c, MeV, M = .511, 6.652e-25, 2.998e10, 1.602e-6, 938.8
def sig(b):                                             # Брейт - Уилер, в единицах sT
    return 3 / 16 * (1 - b * b) * ((3 - b ** 4) * np.log((1 + b) / (1 - b)) - 2 * b * (2 - b * b))
mu = (np.arange(400) + .5) / 200 - 1
def sbar(E, e):                                         # среднее по углам, с множителем (1 - mu)
    s = E * e[:, None] * (1 - mu) / 2 / me ** 2
    b = np.sqrt(np.clip(1 - 1 / np.maximum(s, 1 + 1e-12), 0, 1 - 1e-12))
    return (np.where(s > 1, sig(b), 0) * (1 - mu)).mean(1)
def tau(E, kap, lam, R):                                # kap - доля на ln e, lam - в пределах Эддингтона, R - в GM/c^2
    le = np.linspace(log(1e-3), log(.2), 600); e = np.exp(le)   # МэВ
    n = kap * lam * 1.26e38 / (4 * pi * R ** 2 * 1.477e5 ** 2 * c * e * MeV)   # x 1/M: масса сокращается
    return float((n * sbar(E, e)).sum() * (le[1] - le[0]) * sT * R * 1.477e5)
print('Сечение: наибольшее', f'{sig(np.linspace(.01, .99, 999)).max():.3f} sT (должно быть около 0,26)')
V = {'Ц (3 точки)': 3, 'В (7 точек)': 7}
print('2. Позитроний: Ц - 2 кванта, В - 6. Видно: одна форма 2, другая 3; 4 кванта 1,1e-6, 5 квантов 1,7e-6 -> В противоречит; 3 кванта не даёт ни один вариант')
lim, p, q = 2.98e-5, (5.4e-11, 7.9e-10), (4.0, 39.4)
def verdict(a, b, o): return 'противоречит' if a > o else 'не противоречит' if b < o else 'не решает'
BG = {3: 3.5, 7: 3.9}
for name, n in V.items():
    E = M / n; m1, m2 = E * .077, E * .094
    print(name, f'- кванты вдали {E * .070:.0f}..{E * .124:.0f} МэВ, средние {m1:.0f} и {m2:.0f}')
    hi, lo, mid = tau(m1, .04, 1, 6), tau(m2, .01, .1, 30), tau((m1 + m2) / 2, .02, .3, 10)
    a, b = q[0] * exp(-hi), q[1] * exp(-lo)
    print(f'  квазары: толщина {lo:.2f}..{hi:.0f}, средние числа {mid:.1f}; фон {a:.1e}..{b:.1f} против {BG[n]} -> {verdict(a, b, BG[n])}; нужна толщина {log(q[0] / BG[n]):.2f} (малые массы дыр) или {log(q[1] / BG[n]):.1f} (большие)')
    for t, R in (('по правилам, R = 6-35', (6, 35)), ('после поиска, R = 10-225', (10, 225))):
        hi, lo = tau(m1, .35, .02, R[0]), tau(m2, .15, .005, R[1])
        w = p[0] / (m1 * MeV) * exp(-hi), p[1] / (m2 * MeV) * exp(-lo)
        note = '' if E * .124 <= 30 else ' (часть квантов выше 30 МэВ, вне полосы)'
        print(f'  Лебедь X-1, {t}: толщина {lo:.2f}..{hi:.1f}; {w[0]:.1e}..{w[1]:.1e} против {lim:.1e} -> {verdict(*w, lim)}{note}')
