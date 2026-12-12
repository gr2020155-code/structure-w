"""Р-230: закон без случайности. Правила — order_rules_2026-12-12.md (закоммичены до счёта).
python -P -E -X utf8 order_count.py sparc_data gc_data/combined_table.txt gc_data/rv.dat lvdb_data/comb_all.csv wb_data/extract.npz mlr_data/<таблица>"""
import math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, 'growth2_count.py'), encoding='utf-8').read().split("NS = np.linspace(3, 14, 111)")[0]
exec(compile(src, 'growth2_count.py', 'exec'))

print('Часть 1. Ровные несоизмеримые потоки, без случайных чисел: доля промежутков с актом')
XS = (0.1, 0.3, 1.0, 3.0); NW = 200000
print('  K      ' + '  '.join(f'x={x:<6g}' for x in XS))
last = None
for K in (1, 2, 3, 10, 100, 1000):
    row = []
    w = 0.6 + 0.8 * np.mod(np.sqrt(2.0) * np.arange(1, K + 1), 1.0)  # доли темпа, детерминированы
    w = w / w.sum()
    for x in XS:
        hit = np.zeros(NW, bool); t0 = 1e6
        for f in w * x * (1 + 1e-4 * math.pi):
            t = np.arange(math.ceil(t0 * f), math.floor((t0 + NW) * f) + 1) / f - t0
            i = t.astype(np.int64); hit[i[(i >= 0) & (i < NW)]] = True
        row.append(hit.mean())
    print(f'  {K:<5d}  ' + '  '.join(f'{v:8.4f}' for v in row)); last = row
print('  1−e^−x ' + '  '.join(f'{1 - math.exp(-x):8.4f}' for x in XS))
print('  min1x  ' + '  '.join(f'{min(1, x):8.4f}' for x in XS))
okm = max(abs(v - 1 + math.exp(-x)) for v, x in zip(last, XS))
print(f'  наибольшее отличие при K = 1000: {okm:.4f} -> {"случайность не нужна" if okm < 0.01 else "не сходится"}')

MU = {'Д1': lambda X: X / (1 + X), 'Д2': lambda X: -np.expm1(-X / (1 + X)), 'Д0': lambda X: np.minimum(1.0, X)}


def tab(kind, Xc=np.inf):
    y = 10 ** LY; mu = MU[kind]
    lo = np.log(y); hi = np.log(3 * y + 3 * np.sqrt(y))
    for _ in range(90):
        mid = 0.5 * (lo + hi); X = np.exp(mid); f = X * mu(X) - y
        lo = np.where(f < 0, mid, lo); hi = np.where(f < 0, hi, mid)
    X = np.exp(0.5 * (lo + hi))
    X = np.where(X < Xc, X, np.maximum(Xc, y))
    return np.log10(X)


def solve_ext(aN, g, kind, Xc, B):
    """a при внешнем поле g (входит в X по числу); aN — массив."""
    mu = MU[kind]; lo = aN.copy(); hi = 5 * aN + 5 * np.sqrt(aN * B)
    for _ in range(100):
        mid = np.sqrt(lo * hi); big = mid * mu((mid + g) / B) > aN
        hi = np.where(big, mid, hi); lo = np.where(big, lo, mid)
    a = np.sqrt(lo * hi); cap = Xc * B - g
    return np.where(a + g < Xc * B, a, np.maximum(aN, max(cap, 0.0)))


nE, cE, _ = scan(lambda n: chi2(ASTAR / n, TE), np.linspace(3, 14, 111))
NU = cE / (len(R) - len(names) - 1)
print(f'\nП1. SPARC: точек {len(R)}, галактик {len(names)}; закон E: n = {nE:.2f}, χ²_ν = {NU:.2f}')
BEST = {}
XG = np.r_[10 ** np.linspace(math.log10(0.5), math.log10(300), 57)]
for kind in ('Д1', 'Д2', 'Д0'):
    n0, c0, e0 = scan(lambda n: chi2(ASTAR / n, tab(kind)), np.linspace(1, 20, 96))
    d0 = (c0 - cE) / NU
    if kind == 'Д0':
        BEST[kind] = (d0, n0, np.inf); print(f'  {kind}: n = {n0:.2f}, Δ = {d0:+.1f}'); continue
    prof = []
    for Xc in XG:
        T = tab(kind, Xc); n, c, e = scan(lambda n: chi2(ASTAR / n, T), np.linspace(1, 20, 77)); prof.append(((c - cE) / NU, n, Xc))
    i = min(range(len(prof)), key=lambda j: prof[j][0]); b = prof[i]
    for Xc in b[2] * 10 ** np.linspace(-0.05, 0.05, 11):
        T = tab(kind, Xc); n, c, e = scan(lambda n: chi2(ASTAR / n, T), np.linspace(b[1] - 0.6, b[1] + 0.6, 25))
        if (c - cE) / NU < b[0]: b = ((c - cE) / NU, n, Xc)
    print(f'  {kind} без порога: n = {n0:.2f}, Δ = {d0:+.1f}')
    print('     порог X_п: ' + ', '.join(f'{p[2]:.3g}: {p[0]:+.0f}' for p in prof[::4]))
    seen = b[0] <= d0 - 25 and 0 < i < len(prof) - 1
    print(f'  {kind} с порогом:  n = {b[1]:.2f}, X_п = {b[2]:.2f} (a_п = {b[2] * ASTAR / b[1]:.2e} м/с²), Δ = {b[0]:+.1f} -> порог {"виден" if seen else "не виден"}')
    BEST[kind] = b

# ---------- перенос ----------
data, _ = sc.load(LV)
br = [o for o in data['sat'] if o['MV'] <= -7.67]
comb, _ = gc.read_combined(CT); prf, _ = gc.read_rv(RV); objs, _ = gc.build(comb, prf)
slow = gc.groups(objs, 20.0, 30.0)[('снаружи', 'медленные')]
ex = {}
for l in open(CT, encoding='utf-8'):
    if l.startswith('#') or not l.strip(): continue
    t = l.split()
    if len(t) in (34, 37): ex[t[0].replace('_', ' ')] = (float(t[1 + 23]), float(t[1 + 16]))


def sg(aN, r12pc, T, B): return math.sqrt(float(accel(np.array([aN]), B, T)[0]) * r12pc * PC / 3) / 1e3


def st(rs, es):
    r = np.array(rs); w = 1 / (np.array(es) ** 2 + 0.05 ** 2)
    return float(np.sum(w * r * r)), float(np.median(r))


def dw(objs, T, B):
    return st([math.log10(o['s'] / sg(sc.predict(o, 'N')[2], 4 / 3 * o['Re'], T, B)) for o in objs], [o['es'] / (o['s'] * math.log(10)) for o in objs])


cEb, mEb = dw(br, TE, ASTAR / nE)
print(f'\nЗакон E, яркие карлики: χ² {cEb:.1f}, медиана {mEb:+.3f}')
obs, _, _ = wb.load(NPZ, MLR); bi = wb.band_idx(obs['la']); qo = wb.q_obs(obs['vt'], bi)
orig = wb.boost_table; CUR = {}


def bt(model, a0):
    if model != 'Д': return orig(model, a0)
    la = np.linspace(-14, -6, 1601); aN = 10 ** la
    return la, solve_ext(aN, wb.GGAL, CUR['k'], CUR['X'], a0) / aN


wb.boost_table = bt; orb = wb.mc_orbits(1.2)
for kind in ('Д1', 'Д2', 'Д0'):
    d, n, Xc = BEST[kind]; B = ASTAR / n; T = tab(kind, Xc)
    print(f'\n== {kind}: n = {n:.2f}, B = {B:.3e}, X_п = {Xc:.2f}')
    ok1 = d < 25
    c1, m1 = dw(br, T, B); c2, m2 = dw(data['field'], T, B)
    ok2 = abs(m1) <= 0.1 and abs(m2) <= 0.1 and c1 <= cEb + 4
    print(f'  П2: яркие χ² {c1:.1f}, медиана {m1:+.3f}; одиночные χ² {c2:.1f}, медиана {m2:+.3f} -> {"да" if ok2 else "нет"}')
    rs = [math.log10(o['s'] / sg(gc.predict(o, 'N')[1], 4 / 3 * o['rh'], T, B)) for o in slow]; m3 = float(np.median(rs)); ok3 = abs(m3) <= 0.1
    print(f'  П3: медиана {m3:+.3f} -> {"да" if ok3 else "нет"}')
    v4 = 'нет'
    if np.isfinite(Xc):
        rb = {1.0: [], 0.1: []}; line = '  П4: размер при рождении, пк: '
        for o in slow:
            if o['name'] not in ('Pal 4', 'Pal 14', 'Pyxis'): continue
            lgM, rhm = ex[o['name']]; line += f"{o['name']} "
            for eta in (1.0, 0.1):
                r = math.sqrt(G * 10 ** lgM * MSUN / 2 / (Xc / eta * B)) / PC; rb[eta].append(r); line += f'η={eta:g}: {r:.2f}; '
        v4 = 'возможно' if min(rb[0.1]) >= 1 else 'на пределе' if min(rb[1.0]) >= 1 else 'нет'
        print(line + f'-> {v4}')
    CUR.update(k=kind, X=Xc)
    q = wb.q_sim(wb.simulate(obs, orb, 1.6, 'Д', B), bi)
    s5 = abs(qo['low'] - q['low']) / 0.062; s5b = abs(q['B2'] - 0.961) / 0.049; ok5 = s5 <= 2
    print('  П5: ' + '  '.join(f'{k} {q[k]:.3f}' for k in ['B1', 'B2', 'B3', 'B4', 'low']) + f'; «слабые» {s5:.1f}σ -> {"да" if ok5 else "нет"}; полоса 5–8: {s5b:.1f}σ -> {"да" if s5b <= 2 else "нет"}')
    aNep = G * MSUN / (30.07 * 1.496e11) ** 2; extra = solve_ext(np.array([aNep]), wb.GGAL, kind, Xc, B)[0] - aNep; ok6 = extra < 1e-14
    print(f'  П6: у Нептуна a_N = {aNep:.2e}, порог {Xc * B:.2e}; добавка {extra:.1e} -> {"да" if ok6 else "нет"}')
    v = 'отвергнут' if not (ok1 and ok2 and ok6) else 'держится' if ok5 and (ok3 or v4 == 'возможно') else 'держится частично'
    print(f'  ВЕРДИКТ {kind}: {v}')
