"""После счёта Р-230, не проверка: (1) почему часть 1 не сошлась; (2) карлики при других Υ; (3) устойчивость порога Д1.
python -P -E -X utf8 order_post.py <те же пути, что у order_count.py>"""
import math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
full = open(os.path.join(HERE, 'order_count.py'), encoding='utf-8').read()
g2 = open(os.path.join(HERE, 'growth2_count.py'), encoding='utf-8').read().split("NS = np.linspace(3, 14, 111)")[0]
exec(compile(g2, 'growth2_count.py', 'exec'))
exec(compile("MU = {" + full.split("MU = {", 1)[1].split("def solve_ext", 1)[0], 'order_count.py', 'exec'))

print('1. Ровные потоки, темпы по корням простых чисел (вместо почти равномерной сетки темпов), без случайных чисел')
pr = []; k = 2
while len(pr) < 3000:
    if all(k % p for p in pr if p * p <= k): pr.append(k)
    k += 1
XS = (0.1, 0.3, 1.0, 3.0); NW = 200000
for K in (10, 100, 1000, 3000):
    w = 0.6 + 0.8 * np.mod(1000 * np.sqrt(np.array(pr[:K], float)), 1.0); w /= w.sum(); row = []
    for x in XS:
        hit = np.zeros(NW, bool); t0 = 1e9
        for f in w * x:
            t = np.arange(math.ceil(t0 * f), math.floor((t0 + NW) * f) + 1) / f - t0
            i = np.floor(t).astype(np.int64); hit[i[(i >= 0) & (i < NW)]] = True
        row.append(hit.mean())
    print(f'  K={K:<5d} ' + '  '.join(f'{v:.4f}' for v in row) + f"   наибольшее отличие {max(abs(v - 1 + math.exp(-x)) for v, x in zip(row, XS)):.4f}")
print('  1−e^−x  ' + '  '.join(f'{1 - math.exp(-x):.4f}' for x in XS))

TB = table(0.19); LAW = {'E': (TE, ASTAR / 6.0), 'б': (TB, ASTAR / 8.05), 'Д1': (tab('Д1', 3.18), ASTAR / 7.5)}
print('\n2. Карлики при разных Υ: медиана (χ²)')
data, _ = sc.load(LV); br = [o for o in data['sat'] if o['MV'] <= -7.67]
for U in (2.0, 2.25, 2.5):
    line = f'  Υ = {U}: '
    for nm, (T, B) in LAW.items():
        r = []; e = []
        for o in br:
            aN = sc.predict(o, 'N')[2] * U / 2
            r.append(math.log10(o['s'] / (math.sqrt(float(accel(np.array([aN]), B, T)[0]) * 4 / 3 * o['Re'] * PC / 3) / 1e3))); e.append(o['es'] / (o['s'] * math.log(10)))
        r = np.array(r); w = 1 / (np.array(e) ** 2 + 0.05 ** 2); line += f'{nm} {np.median(r):+.3f} ({np.sum(w * r * r):.0f});  '
    print(line)

print('\n3. Вращение по галактикам')


def per(B, T):
    a = accel(gbar, B, T); Vm = np.sqrt(a * R[:, None] * KPC) / KMS
    return (np.add.reduceat(((V[:, None] - Vm) / eV[:, None]) ** 2, starts, axis=0) + PRIOR[None, :]).min(axis=1)


NU = 18.30; pE, pb, p1 = (per(LAW[k][1], LAW[k][0]) for k in ('E', 'б', 'Д1')); p0 = per(ASTAR / 6.8, tab('Д1'))
print(f'  Д1 лучше E: {int((p1 < pE).sum())} из {len(pE)}; Д1 лучше своего вида без порога: {int((p1 < p0).sum())}; (б) лучше Д1: {int((pb < p1).sum())}')
for nm, d in (('Д1 − E', p1 - pE), ('Д1 − Д1 без порога', p1 - p0), ('(б) − Д1', pb - p1)):
    s = np.sort(d); print(f'  {nm}: Δ = {d.sum() / NU:+.0f}; без 10 самых выигравших {s[10:].sum() / NU:+.0f}; медиана по галактике {np.median(d) / NU:+.3f}')
