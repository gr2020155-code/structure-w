"""Р-228: два пути, как тяготение учащает рост связей: (а) плотность целого, (б) акты поля.
Правила — growth2_rules_2026-12-12.md (коммит fcbbd6d).
python -P -E -X utf8 growth2_count.py sparc_data gc_data/combined_table.txt gc_data/rv.dat lvdb_data/comb_all.csv wb_data/extract.npz mlr_data/<таблица>"""
import csv, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import gc_count as gc
import sat_count as sc
import wb_count as wb

SP, CT, RV, LV, NPZ, MLR = sys.argv[1:7]
G = 6.674e-11; MSUN = 1.989e30; PC = 3.0857e16; KPC = 3.0857e19; KMS = 1e3; C = 2.99792458e8
G0 = 0.735 * 100 * KMS / (1e3 * KPC); ASTAR = C * G0
RHOC = 3 * G0 ** 2 / (8 * math.pi * G)  # кг/м³
LAMB = 0.70

# ---------- безразмерный закон: phi(y) = a/B при y = a_N/B ----------
LY = np.linspace(-9, 9, 7201)


def table(N0=None):
    """N0=None — закон E; иначе вариант (б): x = X e^{N0 X}/(1+X)."""
    y = 10 ** LY
    if N0 is None:
        xe = lambda X: X
    else:
        xe = lambda X: np.exp(np.minimum(np.log(X) + N0 * X, 600.0)) / (1 + X)
    lo = np.log(y); hi = np.log(2 * y + 2 * np.sqrt(y) + 1e-300)
    for _ in range(90):
        mid = 0.5 * (lo + hi); X = np.exp(mid)
        f = X * (-np.expm1(-xe(X))) - y
        lo = np.where(f < 0, mid, lo); hi = np.where(f < 0, hi, mid)
    return 0.5 * (lo + hi) / math.log(10)


def accel(aN, B, T):
    ly = np.log10(aN) - np.log10(B)
    q = np.interp(ly, LY, T)
    q = np.where(ly > LY[-1], T[-1] + (ly - LY[-1]), np.where(ly < LY[0], T[0] + 0.5 * (ly - LY[0]), q))
    return 10 ** (q + np.log10(B))


TE = table()

# ---------- SPARC, машина Р-214 ----------
def data_lines(path):
    L = open(path, encoding='ascii').read().splitlines()
    last = max(i for i, s in enumerate(L) if s.startswith('-----'))
    return [s for s in L[last + 1:] if s.strip()]


T1 = {}
for s in data_lines(f'{SP}/SPARC_Lelli2016c.mrt'):
    t = s.split(); assert len(t) == 19, s
    T1[t[0]] = dict(Inc=float(t[5]), L=float(t[7]), Reff=float(t[9]), SBeff=float(t[10]), SBdisk=float(t[12]), Q=int(t[17]))
ROWS = []
for s in data_lines(f'{SP}/MassModels_Lelli2016c.mrt'):
    t = s.split(); assert len(t) == 10, s
    ROWS.append((t[0],) + tuple(float(x) for x in t[2:8]))
UPS = 0.5 * 10 ** np.linspace(np.log10(0.4), np.log10(2.0), 71)
PRIOR = ((np.log10(UPS) - np.log10(0.5)) / 0.1) ** 2
sq = lambda x: x * np.abs(x)
P = [r for r in ROWS if T1[r[0]]['Q'] <= 2 and T1[r[0]]['Inc'] >= 30.0 and r[2] > 0 and r[1] > 0 and r[3] / r[2] < 0.1]
P.sort(key=lambda r: r[0])
gal = np.array([r[0] for r in P]); R, V, eV, Vg, Vd, Vb = (np.array([r[i] for r in P]) for i in range(1, 7))
starts = np.r_[0, np.where(gal[1:] != gal[:-1])[0] + 1]; names = gal[starts]
gi = np.searchsorted(names, gal)
gbar = np.maximum((sq(Vg)[:, None] + UPS[None, :] * (sq(Vd) + 1.4 * sq(Vb))[:, None]) * KMS ** 2 / (R[:, None] * KPC), 1e-14)


def chi2(B, T):
    a = accel(gbar, B, T); Vm = np.sqrt(a * R[:, None] * KPC) / KMS
    S = np.add.reduceat(((V[:, None] - Vm) / eV[:, None]) ** 2, starts, axis=0) + PRIOR[None, :]
    return float(S.min(axis=1).sum())


def scan(fun, grid):
    c = np.array([fun(x) for x in grid]); i = int(np.argmin(c)); return grid[i], c[i], i in (0, len(grid) - 1)


def rho_half(Mstar, re_pc):
    r = 4 / 3 * re_pc
    return 3 * (Mstar / 2) / (4 * math.pi * r ** 3) * MSUN / PC ** 3


NS = np.linspace(3, 14, 111)
nE, cE, _ = scan(lambda n: chi2(ASTAR / n, TE), NS)
NU = cE / (len(R) - len(names) - 1)
print(f'П1. SPARC: точек {len(R)}, галактик {len(names)}; закон E: n = {nE:.2f}, χ²_ν = {NU:.2f}')

print('\n== Вариант (а): плотность целого')
rho_g = np.array([rho_half(0.5 * T1[g]['L'] * 1e9, T1[g]['Reff'] * 1e3) for g in names])
f_g = np.sqrt(rho_g / RHOC + LAMB)
print(f'  (а1) lg ρ½ (M☉/пк³): {np.log10(rho_g * PC ** 3 / MSUN).min():.2f}…{np.log10(rho_g * PC ** 3 / MSUN).max():.2f}; f: медиана {np.median(f_g):.0f}, от {f_g.min():.0f} до {f_g.max():.0f}')
f2 = np.sqrt(3 * gbar / (4 * math.pi * G * R[:, None] * KPC) / RHOC + LAMB)
print(f'  (а2) местное f: медиана {np.median(f2):.0f}, от {f2.min():.0f} до {f2.max():.0f}')
N0A = np.r_[0.0, 10 ** np.linspace(-6, 0.5, 66)]
RES = {}
for tag, f in (('а1', f_g[gi][:, None]), ('а2', f2)):
    def a0loc(B, N0):
        return np.maximum(B * 10 ** (np.log10(f) - N0 * (f - 1) / math.log(10)), 1e-60)
    best = (1e99,)
    for N0 in N0A:
        for lb in np.arange(-15, -8.0, 0.1):
            c = chi2(a0loc(10 ** lb, N0), TE)
            if c < best[0]: best = (c, N0, 10 ** lb)
    # уточнение
    c, N0, B = best
    for N1 in N0 * np.linspace(0.85, 1.15, 9) if N0 > 0 else [0.0]:
        for lb in np.log10(B) + np.linspace(-0.1, 0.1, 9):
            cc = chi2(a0loc(10 ** lb, N1), TE)
            if cc < best[0]: best = (cc, N1, 10 ** lb)
    cn = min((chi2(a0loc(ASTAR / 6, N0), TE), N0) for N0 in N0A)
    print(f'  ({tag}) B свободно: N₀ = {best[1]:.3g}, B = {best[2]:.3g} м/с² (a*/{ASTAR / best[2]:.3g}); Δ = {(best[0] - cE) / NU:+.1f}')
    print(f'  ({tag}) B = a*/6:   N₀ = {cn[1]:.3g}; Δ = {(cn[0] - cE) / NU:+.1f}')
    RES[tag] = (best, cn)
    if tag == 'а1':
        la = np.log10(a0loc(best[2], best[1])[starts, 0])
        print(f'       при лучшем: log a₀ галактик от {la.min():.2f} до {la.max():.2f}, медиана {np.median(la):.2f}')

print('\n== Вариант (б): акты поля')
tabs = {}
bestb = (1e99,)
prof = []
for N0 in np.r_[0.0, 0.05, np.arange(0.1, 3.01, 0.1)]:
    T = table(N0)
    n, c, edge = scan(lambda n: chi2(ASTAR / n, T), np.linspace(1, 14, 66))
    prof.append((N0, n, c))
    if c < bestb[0]: bestb = (c, N0, n)
for N0, n, c in prof:
    print(f'  N₀ = {N0:4.2f}: n = {n:5.2f}, Δ = {(c - cE) / NU:+9.1f}')
for N0 in bestb[1] + np.linspace(-0.09, 0.09, 19):
    if N0 < 0: continue
    T = table(N0)
    n, c, _ = scan(lambda n: chi2(ASTAR / n, T), np.linspace(max(1, bestb[2] - 1), bestb[2] + 1, 41))
    if c < bestb[0]: bestb = (c, N0, n)
cb, N0b, nb = bestb
D1 = (cb - cE) / NU
v1 = 'лучше закона E' if D1 <= -25 else 'отвергнут вращением' if D1 >= 25 else 'не хуже, не различить'
print(f'  лучшее: N₀ = {N0b:.2f}, n = {nb:.2f} (B = {ASTAR / nb:.3e}); Δ = {D1:+.1f} -> {v1}')
TB = table(N0b); BB = ASTAR / nb

# ---------- перенос без подгонки ----------
MODELS = {'E': (TE, ASTAR / nE), 'б': (TB, BB)}


def sig(aN, r12pc, key, g=0.0):
    T, B = MODELS[key]
    if g == 0.0:
        a = float(accel(np.array([aN]), B, T)[0])
    else:  # поле снаружи входит в X по числу
        N0 = None if key == 'E' else N0b
        lo, hi = math.log(aN), math.log(5 * aN + 5 * math.sqrt(aN * B))
        for _ in range(100):
            mid = 0.5 * (lo + hi); a = math.exp(mid); X = (a + g) / B
            x = X if N0 is None else math.exp(min(math.log(X) + N0 * X, 600)) / (1 + X)
            if a * (-math.expm1(-x)) < aN: lo = mid
            else: hi = mid
        a = math.exp(lo)
    return math.sqrt(a * r12pc * PC / 3) / 1e3


def st(rs, es):
    r = np.array(rs); w = 1 / (np.array(es) ** 2 + 0.05 ** 2)
    return float(np.sum(w * r * r)), float(np.median(r))


print('\nП2. Карлики (Υ = 2, без поля хозяина)')
data, _ = sc.load(LV)
br = [o for o in data['sat'] if o['MV'] <= -7.67]; ft = [o for o in data['sat'] if o['MV'] > -7.67]
out2 = {}
for nm, objs in (('яркие спутники', br), ('одиночные', data['field']), ('слабые (сбоку)', ft)):
    line = f'  {nm:16s} N={len(objs):2d}: '
    for key in ('E', 'б'):
        rs, es = [], []
        for o in objs:
            aN = sc.predict(o, 'N')[2]
            rs.append(math.log10(o['s'] / sig(aN, 4 / 3 * o['Re'], key))); es.append(o['es'] / (o['s'] * math.log(10)))
        c, m = st(rs, es); out2[(nm, key)] = (c, m); line += f' {key}: χ² {c:7.1f}, медиана {m:+.3f};'
    print(line)
ok2 = abs(out2[('яркие спутники', 'б')][1]) <= 0.1 and abs(out2[('одиночные', 'б')][1]) <= 0.1 and out2[('яркие спутники', 'б')][0] <= out2[('яркие спутники', 'E')][0] + 4
print(f'  П2 (б): {"проходит" if ok2 else "не проходит"}')

print('\nП3. Медленные далёкие шаровые без памяти (Υ = 2)')
comb, _ = gc.read_combined(CT); prf, _ = gc.read_rv(RV); objs, _ = gc.build(comb, prf)
slow = gc.groups(objs, 20.0, 30.0)[('снаружи', 'медленные')]
ex = {}
for l in open(CT, encoding='utf-8'):
    if l.startswith('#') or not l.strip(): continue
    t = l.split()
    if len(t) in (34, 37): ex[t[0].replace('_', ' ')] = (float(t[1 + 23]), float(t[1 + 16]))
for key in ('E', 'б'):
    rs, es = [], []
    for o in slow:
        aN = gc.predict(o, 'N')[1]
        rs.append(math.log10(o['s'] / sig(aN, 4 / 3 * o['rh'], key))); es.append(o['es'] / (o['s'] * math.log(10)))
    c, m3 = st(rs, es)
    print(f'  {key}: χ² {c:.1f}, медиана {m3:+.3f};  ' + ', '.join(f"{o['name']} {r:+.2f}" for o, r in zip(slow, rs)))
ok3 = abs(m3) <= 0.1
print(f'  П3 (б): {"проходит" if ok3 else "не проходит"}')

print('\nП4. Шаровые с памятью, вариант (б)')
xneed = -math.log(1 - 10 ** -0.1); rb = {1.0: [], 0.1: []}
for o in slow:
    if o['name'] not in ('Pal 4', 'Pal 14', 'Pyxis'): continue
    aN = gc.predict(o, 'N')[1]; X = aN * 10 ** 0.1 / BB
    Xbar = math.log(xneed * (1 + X) / X) / N0b if N0b > 0 else float('inf')
    lgM, rhm = ex[o['name']]; M = 10 ** lgM
    line = f"  {o['name']:7s} X сейчас {X:.2f}; нужно среднее X за жизнь {Xbar:.1f}; M_нач {M:.2e} M☉ (мост), rh,m сейчас {rhm:.1f} пк; размер при рождении: "
    for eta in (1.0, 0.1):
        r = math.sqrt(G * M * MSUN / 2 / (Xbar / eta * BB)) / PC; rb[eta].append(r); line += f'η={eta:g}: {r:.2f} пк  '
    print(line)
v4 = 'возможно' if min(rb[0.1]) >= 1 else 'на пределе' if min(rb[1.0]) >= 1 else 'нет'
print(f'  П4 (б): {v4}')

print('\nП5. Широкие пары у Солнца (поле Галактики в X по числу)')
obs, _, _ = wb.load(NPZ, MLR); bi = wb.band_idx(obs['la']); qo = wb.q_obs(obs['vt'], bi)
orig = wb.boost_table


def bt(model, a0):
    if model != 'Б': return orig(model, a0)
    la = np.linspace(-14, -6, 1601); aN = 10 ** la
    xf = lambda a: np.exp(np.minimum(np.log((a + wb.GGAL) / a0) + N0b * (a + wb.GGAL) / a0, 600)) / (1 + (a + wb.GGAL) / a0)
    lo = aN.copy(); hi = 5 * aN + 5 * np.sqrt(aN * a0)
    for _ in range(90):
        mid = np.sqrt(lo * hi); big = mid * (-np.expm1(-xf(mid))) > aN
        hi = np.where(big, mid, hi); lo = np.where(big, lo, mid)
    return la, np.sqrt(lo * hi) / aN


wb.boost_table = bt
orb = wb.mc_orbits(1.2); SIG = 0.062; q5 = {}
for mdl, a0 in (('N', ASTAR / 6), ('C', ASTAR / 6), ('Б', BB)):
    q = wb.q_sim(wb.simulate(obs, orb, 1.6, mdl, a0), bi); q5[mdl] = q['low']
    print(f'  {mdl}: ' + '  '.join(f'{k} {q[k]:.3f}' for k in ['B1', 'B2', 'B3', 'B4', 'low']) + f"   |данные − модель| = {abs(qo['low'] - q['low']) / SIG:.1f}σ")
ok5 = abs(qo['low'] - q5['Б']) <= 2 * SIG
print(f"  данные «слабые» {qo['low']:.3f} ± {SIG}; П5 (б): {'проходит' if ok5 else 'не проходит'}")

print('\nП6. Ход поштучного a₀ с плотностью диска (кривые созданы по закону варианта)')
src = open(os.path.join(HERE, 'sparc166_count.py'), encoding='utf-8').read().split('\nV = {}')[0]
ns = {'__name__': 'sparc166'}; argv = sys.argv; sys.argv = ['x', SP]; exec(compile(src, 'sparc166_count.py', 'exec'), ns); sys.argv = argv
GP = ns['galaxy_points'](0.5, 0.7)


def trend(gen):
    x, y, e = [], [], []
    for g, pts in sorted(GP.items()):
        if sum(p[1] < 1.2e-10 for p in pts) < 5 or T1[g]['SBdisk'] <= 0: continue
        gb = np.array([p[1] for p in pts]); go = gen(g, gb)
        f = ns['fit_a0']([(a, b, p[2]) for a, b, p in zip(go, gb, pts)])
        if f is None: continue
        x.append(math.log10(T1[g]['SBdisk'])); y.append(f[0]); e.append(max(f[1], 0.005))
    rho, pn, pp = ns['perm'](x, y, n=4000); b, lo, hi = ns['wslope'](x, y, e)
    return len(x), rho, pp, b, lo, hi, float(np.std(y)), float(np.median(y))


N, rho, pp, b, lo, hi, sd, md = trend(lambda g, gb: accel(gb, BB, TB))
ok6 = rho >= 0.10 and 0.031 <= b <= 0.209
print(f'  (б): N={N}, ρ = {rho:+.3f}, наклон {b:+.3f} ({lo:+.3f}…{hi:+.3f}), разброс log a₀ {sd:.3f}, медиана {md:.3f}; данные: ρ +0,264, наклон +0,118 (+0,031…+0,209) -> {"согласно" if ok6 else "не согласно"}')

print('\nСбоку: самые слабые галактики (Д-135)')
rows = {r['key']: r for r in csv.DictReader(open(LV, encoding='utf-8'))}
for k, s in {'segue_1': 3.7, 'willman_1': 4.7, 'bootes_1': 4.0, 'reticulum_2': 2.8}.items():
    o = dict(MV=float(rows[k]['M_V']), Re=float(rows[k]['rhalf_sph_physical'])); aN = sc.predict(o, 'N')[2]
    print(f"  {k:12s} σ данных {s:.1f}; закон E {sig(aN, 4 / 3 * o['Re'], 'E'):.2f}; (б) {sig(aN, 4 / 3 * o['Re'], 'б'):.2f}")

da = min((RES[t][0][0] - cE) / NU for t in RES)
print(f'\nВЕРДИКТ (а): {"отвергнут вращением" if (RES["а1"][0][0] - cE) / NU >= 25 else "прошёл П1"} (а1 Δ = {(RES["а1"][0][0] - cE) / NU:+.1f}; лучший из видов Δ = {da:+.1f})')
if D1 >= 25 or not ok2: vb = 'отвергнут'
elif ok5 and (ok3 or v4 == 'возможно'): vb = 'держится'
else: vb = 'держится частично'
print(f'ВЕРДИКТ (б): {vb}; П1 {v1}; П2 {"да" if ok2 else "нет"}; П3 {"да" if ok3 else "нет"}; П4 {v4}; П5 {"да" if ok5 else "нет"}; П6 {"да" if ok6 else "нет"}')
