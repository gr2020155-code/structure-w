# Магнитные множители состояний атома — правила: atom_g_rules_2026-12-08.md (коммит 21ee99c)
from fractions import Fraction as F
import math

half = F(1, 2)
# состояние: (J, ℓ, знак половины: +1 вдоль, -1 против)
states = {'S1/2': (half, 0, +1), 'P1/2': (half, 1, -1), 'P3/2': (F(3, 2), 1, +1)}


def sq(x, var):
    return x * (x + 1) if var == 'М2' else x * x


def gJ(st, var, gl, gs):
    J, l, sign = states[st]
    s = half
    if var == 'М1':
        return (gl * l + sign * gs * s) / J
    J2, l2, s2 = sq(J, var), sq(F(l), var), sq(s, var)
    return (gl * (J2 + l2 - s2) + gs * (J2 + s2 - l2)) / (2 * J2)


# данные Д-121: (значение, погрешность)
data = {
    'Na': {'S1/2': (2.00229600, 0.00000070), 'P1/2': (0.66581, 0.00012), 'P3/2': (1.33420, 0.00020)},
    'Rb': {'S1/2': (2.00233107, 0.00000026), 'P3/2': (1.33410, 0.00020)},
    'Cs': {'S1/2': (2.002540261, 0.000000027), 'P1/2': (0.665900, 0.000090), 'P3/2': (1.33408749, 0.00000052)},
}
gL_mass = {'Na': 0.99997613, 'Rb': 0.99999369, 'Cs': 0.99999587}  # мост: 1 − m_e/m_ядра (Steck)

print('Шаг 1: g_s = 2, g_l = 1; порог 0,3 %')
for var in ('М1', 'М2', 'М3'):
    vals = {st: gJ(st, var, F(1), F(2)) for st in states}
    print(f'  {var}: ' + ', '.join(f'{st} = {v}' for st, v in vals.items()))
    worst = 0
    for atom, d in data.items():
        for st, (v, e) in d.items():
            dev = (float(vals[st]) - v) / v
            worst = max(worst, abs(dev))
            print(f'     {atom} {st}: W {float(vals[st]):.6f}, данные {v}, отклонение {dev*100:+.3f} %')
    print(f'  {var}: наибольшее отклонение {worst*100:.3f} % —', 'проходит' if worst <= 0.003 else 'не проходит')

alpha = 1 / 137.035999206
a = alpha / (2 * math.pi)
gs = 2 * (1 + a)
print(f'\nШаг 2 (М2): g_s = 2(1 + α/2π) = {gs:.8f}; остаток в σ данных')
for tag, gl_of in (('g_l = 1', lambda at: 1.0), ('g_l = 1 − m_e/m_ядра (мост)', lambda at: gL_mass[at])):
    print(f'  {tag}:')
    for atom, d in data.items():
        for st, (v, e) in d.items():
            w = float(gJ(st, 'М2', F(gl_of(atom)), F(gs)))
            print(f'     {atom} {st}: W {w:.8f}, данные {v}({e}), разность {w - v:+.2e} = {(w - v)/e:+.1f} σ')

aKF, eKF = 0.00119, 0.00005
print(f'\nДля справки: Kusch, Foley 1948 a = {aKF}({eKF}); W первый порядок α/2π = {a:.7f}; разность {(a - aKF)/eKF:+.1f} σ')
