"""После счёта Р-220 (не проверка): какую долю поля хозяина и какой ровный счёт принимают спутники; какой n они просят при одиночном счёте."""
import math, sys
import numpy as np
import sat_count as S


def chi(objs, w=1.0, gu=0.0, n=6.0, ups=2.0):
    a0 = S.ASTAR / n
    r, wt = [], []
    for o in objs:
        L = 10 ** (-0.4 * (o['MV'] - 4.83)); r12 = 4 / 3 * o['Re'] * S.PC
        aN = S.G * ups * L * S.MSUN / 2 / r12 ** 2
        gh = S.host_field(S.M_MW, o['dgc'], a0) + S.host_field(S.M_M31, o['dm31'], a0)
        a = S.solve(aN, a0, w * gh + gu)
        sp = math.sqrt(a * r12 / 3) / 1e3
        rr = math.log10(o['s'] / sp); e = o['es'] / (o['s'] * math.log(10))
        r.append(rr); wt.append(1 / (e * e + S.FLOOR ** 2))
    r = np.array(r); wt = np.array(wt)
    return float(np.sum(wt * r * r)), float(np.median(r))


data, _ = S.load(sys.argv[1])
sats, field = data['sat'], data['field']
bright = [o for o in sats if o['MV'] <= -7.67]; faint = [o for o in sats if o['MV'] > -7.67]
G = (('яркие', bright), ('тусклые', faint), ('одиночные', field))
print('Доля поля хозяина w (x = (a + w·g_host)/a₀), n = 6, Υ = 2: χ² (медиана r)')
for w in (0, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0):
    print(f'  w={w:4.2f}  ' + '  '.join(f'{nm}: {chi(g, w=w)[0]:7.1f} ({chi(g, w=w)[1]:+.2f})' for nm, g in G))
print('Ровный внешний счёт g_u без хозяина (x = (a + g_u)/a₀), n = 6, Υ = 2:')
for gu in (0, 1e-12, 2e-12, 3e-12, 5e-12, 1e-11):
    print(f'  g_u={gu:7.1e}  ' + '  '.join(f'{nm}: {chi(g, w=0, gu=gu)[0]:7.1f} ({chi(g, w=0, gu=gu)[1]:+.2f})' for nm, g in G))
print('Множитель n при одиночном счёте (w = 0), Υ = 2 и Υ = 3:')
for ups in (2.0, 3.0):
    for n in (3, 4, 5, 2 * math.pi, 6, 7, 8, 10, 14):
        print(f'  Υ={ups:.0f} n={n:5.2f}  ' + '  '.join(f'{nm}: {chi(g, w=0, n=n, ups=ups)[0]:7.1f} ({chi(g, w=0, n=n, ups=ups)[1]:+.2f})' for nm, g in G))
