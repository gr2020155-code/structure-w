"""Р-231: закон без насыщения на Земле. Правила — nosat_rules_2026-12-12.md (закоммичены до счёта).
python -P -E -X utf8 nosat_count.py <те же пути, что у order_count.py>"""
import math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
exec(compile(open(os.path.join(HERE, 'growth2_count.py'), encoding='utf-8').read().split("NS = np.linspace(3, 14, 111)")[0], 'growth2_count.py', 'exec'))
oc = open(os.path.join(HERE, 'order_count.py'), encoding='utf-8').read()
exec(compile("MU = {" + oc.split("MU = {", 1)[1].split("nE, cE, _", 1)[0], 'order_count.py', 'exec'))
exec(compile(oc.split("# ---------- перенос ----------", 1)[1].split("ex = {}", 1)[0], 'order_count.py', 'exec'))
exec(compile("def sg" + oc.split("def sg", 1)[1].split("cEb, mEb", 1)[0], 'order_count.py', 'exec'))


def use(q): MU['К'] = lambda X: -np.expm1(-X / (1 + X) ** q)


nE, cE, _ = scan(lambda n: chi2(ASTAR / n, TE), np.linspace(3, 14, 111)); NU = cE / (len(R) - len(names) - 1)
print(f'П1. Закон E: n = {nE:.2f}, χ²_ν = {NU:.2f}')
PROF = []
for q in np.r_[np.arange(0, 0.91, 0.1), 0.95]:
    use(q); T = tab('К'); n, c, e = scan(lambda n: chi2(ASTAR / n, T), np.linspace(2, 16, 141)); PROF.append(((c - cE) / NU, q, n))
    aN = G * MSUN / (30.07 * 1.496e11) ** 2; B = ASTAR / n; ex_ = solve_ext(np.array([aN]), 0.0, 'К', np.inf, B)[0] - aN
    print(f'  q = {q:.2f}: n = {n:5.2f}, Δ = {(c - cE) / NU:+8.1f}; добавка у Нептуна {ex_:.1e}')
best = min(PROF)
for q in best[1] + np.arange(-0.09, 0.095, 0.01):
    if not 0 <= q <= 0.99: continue
    use(q); T = tab('К'); n, c, e = scan(lambda n: chi2(ASTAR / n, T), np.linspace(best[2] - 1, best[2] + 1, 41))
    if (c - cE) / NU < best[0]: best = ((c - cE) / NU, q, n)
use(0.5); T = tab('К'); n5, c5, _ = scan(lambda n: chi2(ASTAR / n, T), np.linspace(4, 12, 161)); d5 = (c5 - cE) / NU
print(f'  лучшее q = {best[1]:.2f}: n = {best[2]:.2f}, Δ = {best[0]:+.1f};  К1 (q = 1/2): n = {n5:.2f}, Δ = {d5:+.1f} -> q = 1/2 {"согласно" if d5 - best[0] < 25 else "не согласно"}')

cEb, mEb = dw(br, TE, ASTAR / nE); print(f'\nЗакон E: яркие карлики χ² {cEb:.1f}, медиана {mEb:+.3f}')
obs, _, _ = wb.load(NPZ, MLR); bi = wb.band_idx(obs['la']); qo = wb.q_obs(obs['vt'], bi); orig = wb.boost_table


def bt(model, a0):
    if model != 'К': return orig(model, a0)
    la = np.linspace(-14, -6, 1601); aN = 10 ** la
    return la, solve_ext(aN, wb.GGAL, 'К', np.inf, a0) / aN


wb.boost_table = bt; orb = wb.mc_orbits(1.2)
for nm, q, n, d in (('К1', 0.5, n5, d5), ('К2 (лучшее q)', best[1], best[2], best[0])):
    use(q); B = ASTAR / n; T = tab('К'); print(f'\n== {nm}: q = {q:.2f}, n = {n:.2f}, B = {B:.3e}')
    c1, m1 = dw(br, T, B); c2, m2 = dw(data['field'], T, B); ok2 = abs(m1) <= 0.1 and abs(m2) <= 0.1 and c1 <= cEb + 4
    print(f'  П2: яркие χ² {c1:.1f}, медиана {m1:+.3f}; одиночные χ² {c2:.1f}, медиана {m2:+.3f} -> {"да" if ok2 else "нет"}')
    m3 = float(np.median([math.log10(o['s'] / sg(gc.predict(o, 'N')[1], 4 / 3 * o['rh'], T, B)) for o in slow])); ok3 = abs(m3) <= 0.1
    print(f'  П3: медиана {m3:+.3f} -> {"да" if ok3 else "нет"}')
    qq = wb.q_sim(wb.simulate(obs, orb, 1.6, 'К', B), bi); s5 = abs(qo['low'] - qq['low']) / 0.062; s5b = abs(qq['B2'] - 0.961) / 0.049; ok5 = s5 <= 2
    print('  П5: ' + '  '.join(f'{k} {qq[k]:.3f}' for k in ['B1', 'B2', 'B3', 'B4', 'low']) + f'; «слабые» {s5:.1f}σ -> {"да" if ok5 else "нет"}; полоса 5–8: {s5b:.1f}σ -> {"да" if s5b <= 2 else "нет"}')
    aN = G * MSUN / (30.07 * 1.496e11) ** 2; ex_ = solve_ext(np.array([aN]), wb.GGAL, 'К', np.inf, B)[0] - aN; ok6 = ex_ < 1e-14
    print(f'  П6: добавка у Нептуна {ex_:.1e} -> {"да" if ok6 else "нет"}')
    v = 'отвергнут' if d >= 25 or not ok2 or not ok6 else 'держится' if ok3 and ok5 else 'держится частично'
    print(f'  ВЕРДИКТ {nm}: {v} (Δ = {d:+.1f})')
for nm, a in (('Земля, поверхность', 9.81), ('Сатурн', G * MSUN / (9.58 * 1.496e11) ** 2)):
    X = a / (ASTAR / n5); print(f'  {nm}: X = {X:.1e}; рост связей по К1 чаще фона в {math.sqrt(1 + X):.1e} раз')
