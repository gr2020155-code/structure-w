# Правила: points_light_rules_2026-12-12.md (коммит 13fe49c). Единицы GM/c^2 = 1, горловина r = 1.
import numpy as np
from math import e, exp, pi, sqrt
MeV, M = 1.602e-6, 938.8
R = lambda r: r * exp(1 / r); f = lambda r: exp(-1 / r)
mu = (np.arange(8000) + .5) / 4000 - 1; ph = (np.arange(800) + .5) / 800 * 2 * pi
MU, PH = np.meshgrid(mu, ph, indexing='ij'); S = np.sqrt(1 - MU ** 2); nr, nt = MU, S * np.cos(PH)
def k(vr, vt):
    v2 = vr ** 2 + vt ** 2; g = 1 / sqrt(1 - v2); vn = vr * nr + vt * nt
    en = g * (1 + vn); cr = (nr + ((g - 1) / v2 * vn + g) * vr) / en
    b = np.sqrt(np.clip(1 - cr ** 2, 0, 1)) * R(1) / f(1); ok = (cr > 0) & (b < 2 * e)
    x = en[ok] * f(1); return ok.mean(), x.min(), x.max(), (x * x).sum() / x.sum(), x.sum() / en.size
r0 = 3 + sqrt(5); E0 = f(r0) * sqrt((r0 - 1) / (r0 - 2)); g0 = E0 / f(r0); L0 = R(r0) * sqrt(g0 ** 2 - 1)
g = E0 * e; vt = L0 / R(1) / g
T = {'прямо вниз': k(-sqrt(1 - e ** -2), 0), 'срыв с диска': k(-sqrt(1 - g ** -2 - vt ** 2), vt)}
for n, t in T.items(): print(f'{n}: квантов наружу {t[0]:.2e}, энергия вдали / в системе вещества {t[1]:.3f}..{t[2]:.3f}, средняя {t[3]:.3f}, доля энергии {t[4]:.2e}')
lo, hi = min(t[1] for t in T.values()), max(t[2] for t in T.values())
p = 5.4e-11, 7.9e-10; q = 4.0, 39.4                      # Р-234
lim = (3.9e-7 + 2 * 4.0e-7) * 25                          # COMPTEL 5-30 МэВ, измеренное + 2 ошибки
def verdict(a, b, o): return 'противоречит' if a > o else 'не противоречит' if b < o else 'не решает'
def bg(a, b):
    N = 2.2e-4; s = 0.
    if a < 3: h = min(b, 3); s += N * 3 ** 3.3 * (a ** -1.3 - h ** -1.3) / 1.3
    if b > 3: s += N * 9 * np.log(b / max(a, 3))
    return s * 1e3
print(f'COMPTEL 5-30 МэВ, Лебедь X-1: предел {lim:.2e} кванта/см2/с')
for n in (2, 4, 6, 7):
    E = M / n; a, b = E * lo, E * hi
    m1, m2 = E * T['прямо вниз'][3], E * T['срыв с диска'][3]
    w = p[0] / (m1 * MeV), p[1] / (m2 * MeV)
    W0 = 4e-8 / .0548 * T['прямо вниз'][4] / (m1 * MeV), 5e-8 / .0548 * T['срыв с диска'][4] / (m2 * MeV)
    c = verdict(*w, lim) if a >= 5 and b <= 30 else f'вне полосы или частично (кванты {a:.0f}..{b:.0f} МэВ)'
    o = bg(a / 5, b / 1.5)
    print(f'n = {n}: кванты вдали {a:.1f}..{b:.1f} МэВ (средняя {m1:.1f} и {m2:.1f}); Лебедь: {w[0]:.1e}..{w[1]:.1e} -> {c}; отдача 0,055: {W0[0]:.1e}..{W0[1]:.1e}'
          f'; фон {a / 5:.1f}..{b / 1.5:.1f} МэВ: {o:.1f} против {q[0]}..{q[1]} -> {verdict(*q, o)}')
