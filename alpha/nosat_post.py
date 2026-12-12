"""После счёта Р-231, не проверка: ход a₀ с плотностью диска (критерий П6 из правил Р-228), карлики при других Υ, К1 по галактикам.
python -P -E -X utf8 nosat_post.py <те же пути>"""
import math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
g2 = open(os.path.join(HERE, 'growth2_count.py'), encoding='utf-8').read()
exec(compile(g2.split("NS = np.linspace(3, 14, 111)")[0], 'growth2_count.py', 'exec'))
oc = open(os.path.join(HERE, 'order_count.py'), encoding='utf-8').read()
exec(compile("MU = {" + oc.split("MU = {", 1)[1].split("def solve_ext", 1)[0], 'order_count.py', 'exec'))
MU['К'] = lambda X: -np.expm1(-X / np.sqrt(1 + X))
LAW = {'E': (TE, ASTAR / 6.0), 'б': (table(0.19), ASTAR / 8.05), 'К1': (tab('К'), ASTAR / 7.0)}
src = open(os.path.join(HERE, 'sparc166_count.py'), encoding='utf-8').read().split('\nV = {}')[0]
ns = {'__name__': 'sparc166'}; argv = sys.argv; sys.argv = ['x', SP]; exec(compile(src, 'sparc166_count.py', 'exec'), ns); sys.argv = argv
GP = ns['galaxy_points'](0.5, 0.7)
exec(compile("def trend" + g2.split("def trend", 1)[1].split("N, rho, pp", 1)[0], 'growth2_count.py', 'exec'))
for nm in ('б', 'К1'):
    T, B = LAW[nm]; N, rho, pp, b, lo, hi, sd, md = trend(lambda g, gb: accel(gb, B, T))
    print(f'Ход a₀ с плотностью диска, {nm}: N={N}, ρ {rho:+.3f}, наклон {b:+.3f} ({lo:+.3f}…{hi:+.3f}), разброс {sd:.3f}; данные: ρ +0,264, наклон +0,118 (+0,031…+0,209), разброс 0,274 -> {"согласно" if rho >= 0.1 and 0.031 <= b <= 0.209 else "не согласно"}')
data, _ = sc.load(LV); br = [o for o in data['sat'] if o['MV'] <= -7.67]
for U in (2.0, 2.25, 2.5):
    line = f'Карлики, Υ = {U}: '
    for nm, (T, B) in LAW.items():
        r = np.array([math.log10(o['s'] / (math.sqrt(float(accel(np.array([sc.predict(o, 'N')[2] * U / 2]), B, T)[0]) * 4 / 3 * o['Re'] * PC / 3) / 1e3)) for o in br]); e = np.array([o['es'] / (o['s'] * math.log(10)) for o in br])
        line += f'{nm} {np.median(r):+.3f} ({np.sum(r * r / (e ** 2 + 0.05 ** 2)):.0f});  '
    print(line)


def per(T, B):
    Vm = np.sqrt(accel(gbar, B, T) * R[:, None] * KPC) / KMS
    return (np.add.reduceat(((V[:, None] - Vm) / eV[:, None]) ** 2, starts, axis=0) + PRIOR[None, :]).min(axis=1)


p = {k: per(*v) for k, v in LAW.items()}; d = p['К1'] - p['E']; s = np.sort(d)
print(f'К1 лучше E: {int((d < 0).sum())} из {len(d)}; Δ {d.sum() / 18.3:+.0f}, без 10 самых выигравших {s[10:].sum() / 18.3:+.0f}; (б) лучше К1: {int((p["б"] < p["К1"]).sum())}, Δ(б − К1) {(p["б"] - p["К1"]).sum() / 18.3:+.0f}')
