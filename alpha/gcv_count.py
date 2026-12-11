"""Р-223: допущения Р-222 и два варианта В-561 п. 5. Правила — gcv_rules_2026-12-11.md (коммит d626b79)."""
import csv, math, os, re, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gc_count as gc
import sat_count as sc

A0 = gc.ASTAR / 6
LOG10 = math.log(10)


def fnum(r, k):
    try:
        v = float(r[k]); return v if math.isfinite(v) else None
    except (ValueError, KeyError, TypeError):
        return None


def norm(name):
    s = re.sub(r'[^a-z0-9]', '', name.lower()).replace('palomar', 'pal')
    return re.sub(r'(?<=[a-z])0+(?=\d)', '', s)


# ---------- данные Baumgardt с полными столбцами ----------
def read_combined_full(path):
    out = {}
    for l in open(path, encoding='utf-8'):
        if l.startswith('#') or not l.strip():
            continue
        t = l.split()
        if len(t) not in (34, 37):
            continue
        v = t[1:]
        out[t[0].replace('_', ' ')] = dict(Rsun=float(v[2]), R=float(v[4]), mass=float(v[8]), ml=float(v[12]), rh=float(v[15]), rhm=float(v[16]))
    return out


def gc_objs(ct, rv, mode='w', radius='rhl'):
    comb = read_combined_full(ct); prof, _ = gc.read_rv(rv)
    objs = []
    for name, c in comb.items():
        bins = [b for b in prof.get(name, []) if b[4] == 'RV']
        if not (c['mass'] > 0 and c['ml'] > 0 and c['rh'] > 0):
            continue
        if mode in ('out', 'in'):
            rpc = lambda b: b[0] * c['Rsun'] * 1e3 / 206265
            bins = [b for b in bins if (rpc(b) >= c['rh']) == (mode == 'out')]
        if not bins:
            continue
        e = np.array([0.5 * (b[2] + b[3]) for b in bins]); s2 = np.array([b[1] ** 2 for b in bins])
        w = 1 / e ** 2 if mode != 'u' else np.ones(len(bins))
        sig = math.sqrt(float(np.sum(w * s2) / np.sum(w)))
        es = 1 / math.sqrt(float(np.sum(1 / e ** 2))) if mode != 'u' else math.sqrt(float(np.sum(e ** 2))) / len(bins)
        if not sig > 0 or es / sig >= 0.5:
            continue
        rh = c['rh'] if radius == 'rhl' else c['rhm'] * 3 / 4  # predict умножает на 4/3
        if not rh > 0:
            continue
        objs.append(dict(name=name, R=c['R'], L=c['mass'] / c['ml'], rh=rh, s=sig, es=es, ml=c['ml'], rhl=c['rh'], rhm=c['rhm']))
    return objs


def slow_outer(objs, ups=2.0):
    return [o for o in objs if o['R'] > 30 and gc.predict(o, 'N', ups=ups)[1] < A0]


def med_r(objs, model, **kw):
    if not objs:
        return float('nan')
    return float(np.median([math.log10(o['s'] / pred_gc(o, model, **kw)) for o in objs]))


def pred_gc(o, model, vflat=False, ups=2.0):
    if model == 'Cflat':
        r12 = 4 / 3 * o['rh'] * gc.PC
        aN = gc.G * ups * o['L'] * gc.MSUN / 2 / r12 ** 2
        a = gc.solve(aN, A0, gc.VC ** 2 / (max(o['R'], 0.5) * gc.KPC))
        return math.sqrt(a * r12 / 3) / 1e3
    return gc.predict(o, model, ups=ups)[0]


# ---------- LVDB ----------
def lvdb_rows(path):
    return list(csv.DictReader(open(path, encoding='utf-8')))


def lv_obj(r):
    s, em, ep, ul = fnum(r, 'vlos_sigma'), fnum(r, 'vlos_sigma_em'), fnum(r, 'vlos_sigma_ep'), fnum(r, 'vlos_sigma_ul')
    MV, Re = fnum(r, 'M_V'), fnum(r, 'rhalf_sph_physical')
    return dict(key=r['key'], table=r['table'], s=s, em=em, ep=ep, ul=ul, MV=MV, Re=Re, dgc=fnum(r, 'distance_gc'), dm31=fnum(r, 'distance_m31'),
                conf=fnum(r, 'confirmed_galaxy'), sp=fnum(r, 'metallicity_spectroscopic_sigma'), spul=fnum(r, 'metallicity_spectroscopic_sigma_ul'))


def sp_pred(o, model):  # sat_count.predict: 'I' или 'N'
    return sc.predict(dict(MV=o['MV'], Re=o['Re']), model)[0]


def lvL(o):
    return 10 ** (-0.4 * (o['MV'] - 4.83))


def lv_E(o):
    """E по А-165: скопления Галактики ближе 20 кпк к центру — C (g_гал по числу), остальное — изолированно."""
    L = lvL(o); r12 = 4 / 3 * o['Re'] * gc.PC
    aN = gc.G * 2.0 * L * gc.MSUN / 2 / r12 ** 2
    g = 0.0
    if o['table'].startswith('gc') or o['table'] in ('candidate', 'misc'):
        if o['dgc'] is not None and o['dgc'] < 20:
            g = gc.g_inside(o['dgc'])
    a = gc.solve(aN, A0, g)
    return math.sqrt(a * r12 / 3) / 1e3, aN


def lv_N(o):
    L = lvL(o); r12 = 4 / 3 * o['Re'] * gc.PC
    aN = gc.G * 2.0 * L * gc.MSUN / 2 / r12 ** 2
    return math.sqrt(aN * r12 / 3) / 1e3


# ---------- подгонка log σ = α log L + β log r + c ----------
def fit(objs, nboot=2000, seed=1):
    X = np.array([[math.log10(o['L']), math.log10(o['r']), 1.0] for o in objs])
    y = np.array([math.log10(o['s']) for o in objs])
    e = np.array([o['es'] / (o['s'] * LOG10) for o in objs]); w = 1 / (e ** 2 + 0.05 ** 2)

    def solve(idx):
        W = w[idx]; A = X[idx] * np.sqrt(W)[:, None]; b = y[idx] * np.sqrt(W)
        return np.linalg.lstsq(A, b, rcond=None)[0]
    p = solve(np.arange(len(y)))
    rng = np.random.default_rng(seed)
    B = np.array([solve(rng.integers(0, len(y), len(y))) for _ in range(nboot)])
    C = np.cov(B[:, :2].T)
    return p, C


def d2(p, C, ab):
    D = np.array([p[0] - ab[0], p[1] - ab[1]])
    return float(D @ np.linalg.solve(C, D))


def main(ct, rv, lv):
    print('=== Часть 1. Допущения Р-222')
    base = gc_objs(ct, rv)
    so = slow_outer(base)
    print(f'Основа (как Р-222): медленных снаружи {len(so)}; медиана r_E {med_r(so, "E"):+.3f}, r_C {med_r(so, "C"):+.3f}, r_N {med_r(so, "N"):+.3f}')
    for title, mode in (('Д1 без весов', 'u'), ('Д1 только полосы за rh', 'out'), ('Д1 только полосы внутри rh', 'in')):
        s1 = slow_outer(gc_objs(ct, rv, mode=mode))
        print(f'{title}: N={len(s1)}; r_E {med_r(s1, "E"):+.3f}, r_N {med_r(s1, "N"):+.3f}; ' + ', '.join(f"{o['name']} {math.log10(o['s'] / pred_gc(o, 'E')):+.2f}" for o in s1))
    rat = [o['rhm'] / o['rhl'] for o in base if o['rhm'] > 0]
    print(f'Д2 медиана rh,m/rh,l по {len(rat)} скоплениям: {np.median(rat):.3f} (4/3 = 1,333); у медленных снаружи: '
          + ', '.join(f"{o['name']} {o['rhm'] / o['rhl']:.2f}" for o in so))
    s2 = slow_outer(gc_objs(ct, rv, radius='rhm'))
    print(f'Д2 r₁/₂ = rh,m: N={len(s2)}; r_E {med_r(s2, "E"):+.3f}, r_N {med_r(s2, "N"):+.3f}')
    print(f'Д3 Υ_V по Baumgardt (Ньютон): медиана по всем {np.median([o["ml"] for o in base]):.2f}; у медленных снаружи: '
          + ', '.join(f"{o['name']} {o['ml']:.2f}" for o in so))
    print(f'Д5 поле снаружи g = V_c²/R: медиана r_C {np.median([math.log10(o["s"] / pred_gc(o, "Cflat")) for o in so]):+.3f}')

    rows = lvdb_rows(lv); objs = [lv_obj(r) for r in rows]
    bmap = {norm(o['name']): o for o in base}
    pairs = []
    for o in objs:
        if o['table'] not in ('gc_harris', 'gc_mw_new'):
            continue
        b = bmap.get(norm(o['key'].replace('_', ' ')))
        if b is None:
            continue
        pairs.append((o, b))
    def mlr(vals):
        vals = [v for v in vals if v is not None and math.isfinite(v)]
        return (float(np.median(vals)), len(vals)) if vals else (float('nan'), 0)
    ms = mlr([math.log10(o['s'] / b['s']) for o, b in pairs if o['s']])
    mr = mlr([math.log10(o['Re'] / b['rhl']) for o, b in pairs if o['Re']])
    mL = mlr([math.log10(lvL(o) / b['L']) for o, b in pairs if o['MV'] is not None])
    print(f'Д4 сопоставлено по имени {len(pairs)}; медиана log(LVDB/Baumgardt): σ {ms[0]:+.3f} (N={ms[1]}), радиус {mr[0]:+.3f} (N={mr[1]}), L {mL[0]:+.3f} (N={mL[1]})')
    lvgc = [o for o in objs if o['table'] in ('gc_harris', 'gc_mw_new') and o['s'] and o['em'] is not None and o['ep'] is not None and o['ul'] is None
            and o['MV'] is not None and o['Re'] and o['dgc'] is not None]
    lvso = [o for o in lvgc if o['dgc'] > 30 and sc.predict(dict(MV=o['MV'], Re=o['Re']), 'N')[2] < A0]
    print(f'Д4 скопления LVDB через код спутников: всего {len(lvgc)}, медленных дальше 30 кпк {len(lvso)}: медиана r_I '
          f'{np.median([math.log10(o["s"] / sp_pred(o, "I")) for o in lvso]):+.3f}, r_N {np.median([math.log10(o["s"] / sp_pred(o, "N")) for o in lvso]):+.3f}; '
          + ', '.join(f"{o['key']} {math.log10(o['s'] / sp_pred(o, 'I')):+.2f}" for o in lvso))

    def dwarf_ok(o):
        if o['table'] not in ('dwarf_mw', 'dwarf_m31', 'dwarf_local_field') or o['MV'] is None or o['MV'] <= -16 or not o['Re']:
            return False
        own = o['dgc'] if o['table'] == 'dwarf_mw' else o['dm31'] if o['table'] == 'dwarf_m31' else None
        return not (own is not None and own < 20)
    ulw = [o for o in objs if dwarf_ok(o) and o['conf'] == 1 and o['ul'] is not None]
    below = 0
    print(f'Д7 подтверждённые карлики с верхним пределом σ: {len(ulw)}')
    for o in ulw:
        sI, sN = sp_pred(o, 'I'), sp_pred(o, 'N'); below += o['ul'] < sI
        print(f'   {o["key"]:24s} предел {o["ul"]:.2f}  σ_I {sI:.2f}  σ_N {sN:.2f}  {"ниже σ_I" if o["ul"] < sI else ""}')
    print(f'   ниже σ_I: {below} из {len(ulw)}')
    unc = [o for o in objs if dwarf_ok(o) and o['conf'] != 1 and o['s'] and o['em'] is not None and o['ep'] is not None and o['ul'] is None]
    print(f'Д8 неподтверждённые карлики с σ: {len(unc)}' + ''.join(
        f'\n   {o["key"]:24s} σ {o["s"]:.2f}  r_I {math.log10(o["s"] / sp_pred(o, "I")):+.2f}  r_N {math.log10(o["s"] / sp_pred(o, "N")):+.2f}' for o in unc))

    print('\n=== Часть 2. Вариант (а): признак галактика / скопление')
    tabs_d = ('dwarf_mw', 'dwarf_m31', 'dwarf_local_field'); tabs_c = ('gc_harris', 'gc_mw_new', 'gc_ambiguous', 'candidate', 'misc')
    S = []
    for o in objs:
        if not (o['s'] and o['em'] is not None and o['ep'] is not None and o['ul'] is None and o['MV'] is not None and o['MV'] > -16 and o['Re']):
            continue
        if o['table'] in tabs_d:
            if o['conf'] != 1 or not dwarf_ok(o):
                continue
        elif o['table'] not in tabs_c:
            continue
        sE, aN = lv_E(o); sN = lv_N(o)
        if not (aN < A0 and sE / sN >= 10 ** 0.15):
            continue
        o = dict(o, rE=math.log10(o['s'] / sE), rN=math.log10(o['s'] / sN), L=lvL(o), r=4 / 3 * o['Re'])
        o['likeE'] = abs(o['rE']) < abs(o['rN'])
        o['es'] = 0.5 * (o['em'] + o['ep'])
        o['rho'] = 3 * (o['L'] / 2) / (4 * math.pi * o['r'] ** 3)
        if o['sp'] is not None:
            o['P1'] = o['sp'] >= 0.10
        elif o['spul'] is not None and o['spul'] <= 0.10:
            o['P1'] = False
        else:
            o['P1'] = None
        o['P0'] = o['table'] in tabs_d
        S.append(o)
    print(f'Медленных объектов: {len(S)} (карликов {sum(o["P0"] for o in S)}, скоплений и прочих {sum(not o["P0"] for o in S)}); '
          f'«как E» {sum(o["likeE"] for o in S)}, «как N» {sum(not o["likeE"] for o in S)}')

    def acc(sample, pred):
        return sum(pred(o) == o['likeE'] for o in sample) / len(sample) if sample else float('nan')

    def best(sample, key, both):
        vals = sorted(set(o[key] for o in sample)); best = (0, None, None)
        cuts = [(vals[i] + vals[i + 1]) / 2 for i in range(len(vals) - 1)]
        for t in cuts:
            for d in ((1, -1) if both else (1,)):
                a = acc(sample, lambda o: (o[key] >= t) if d == 1 else (o[key] <= t))
                if a > best[0]:
                    best = (a, t, '≥' if d == 1 else '≤')
        return best

    def report(sample, title):
        print(f'-- {title}: N={len(sample)}')
        print(f'   П0 таблица: доля {acc(sample, lambda o: o["P0"]):.3f}')
        k1 = [o for o in sample if o['P1'] is not None]
        if k1 is sample or len(k1) == len(sample):
            print(f'   П1 разброс ≥ 0,10: доля {acc(sample, lambda o: o["P1"]):.3f}')
        for key, nm, both in (('r', 'П2 размер r₁/₂, пк', True), ('L', 'П3 светимость', True), ('rho', 'П4 плотность L☉/пк³', True)):
            a, t, d = best(sample, key, both)
            print(f'   {nm}: лучший порог {d} {t:.3g} → доля {a:.3f}')
    report(S, 'все медленные')
    K = [o for o in S if o['P1'] is not None]
    report(K, 'медленные с известным П1')
    aP1 = acc(K, lambda o: o['P1'])
    bests = [best(K, key, True)[0] for key in ('r', 'L', 'rho')]
    print('   поштучно (П1: разброс; таблица; r_E; r_N; как E?):')
    for o in sorted(K, key=lambda o: (o['P1'], o['rE'])):
        sp = f"{o['sp']:.2f}" if o['sp'] is not None else f"<{o['spul']:.2f}"
        print(f"     {o['key'][:24]:24s} {sp:>6s} {o['table'][:10]:10s} r₁/₂ {o['r']:6.1f} logL {math.log10(o['L']):5.2f}  r_E {o['rE']:+.2f}  r_N {o['rN']:+.2f}  {'E' if o['likeE'] else 'N'}"
              f"{'' if o['P1'] == o['likeE'] else '  <- не так'}")
    gal = [o for o in K if o['P1']]; clu = [o for o in K if not o['P1']]
    w = lambda o: 1 / ((o['es'] / (o['s'] * LOG10)) ** 2 + 0.05 ** 2)
    chi = lambda sample, f: sum(w(o) * f(o) ** 2 for o in sample)
    print(f'   χ²: смесь по П1 {chi(K, lambda o: o["rE"] if o["P1"] else o["rN"]):.1f}; всё E {chi(K, lambda o: o["rE"]):.1f}; всё N {chi(K, lambda o: o["rN"]):.1f}')
    print(f'   «галактики» П1: {len(gal)}, медиана r_E {np.median([o["rE"] for o in gal]) if gal else float("nan"):+.3f}; '
          f'«скопления» П1: {len(clu)}, медиана r_N {np.median([o["rN"] for o in clu]) if clu else float("nan"):+.3f}')
    v = 'работает' if aP1 >= 0.85 and aP1 >= max(bests) - 0.05 else 'не работает' if aP1 < 0.70 else 'слабо'
    print(f'   Вердикт П1: {v} (доля {aP1:.3f}; лучшие П2–П4 на той же выборке {", ".join(f"{b:.3f}" for b in bests)})')

    print('\n=== Часть 3. Вариант (б): log σ = α log L + β log r₁/₂ + c')
    dw, drop = sc.load(lv)
    D = []
    for o in dw['sat'] + dw['field']:
        sN, _, aN, L = sc.predict(o, 'N')
        if aN < A0:
            D.append(dict(o, L=L, r=4 / 3 * o['Re'], rN=math.log10(o['s'] / sN), rI=math.log10(o['s'] / sc.predict(o, 'I')[0])))
    G = []
    for o in base:
        aN = gc.predict(o, 'N')[1]
        if aN < A0:
            G.append(dict(o, r=4 / 3 * o['rh'], rN=math.log10(o['s'] / gc.predict(o, 'N')[0]), rI=math.log10(o['s'] / gc.predict(o, 'E')[0])))
    models = (('Ньютон', (0.5, -0.5)), ('закон E', (0.25, 0.0)), ('гало (0; 0,25)', (0.0, 0.25)), ('гало (0; 0,5)', (0.0, 0.5)))
    for title, sample in (('медленные карлики Р-220', D), ('медленные шаровые скопления', G)):
        p, C = fit(sample)
        ea, eb = math.sqrt(C[0, 0]), math.sqrt(C[1, 1])
        print(f'-- {title}: N={len(sample)}; α = {p[0]:+.3f} ± {ea:.3f}, β = {p[1]:+.3f} ± {eb:.3f}, corr {C[0, 1] / ea / eb:+.2f}')
        ok = []
        for nm, ab in models:
            dd = d2(p, C, ab)
            print(f'   {nm:16s} d² = {dd:8.1f} {"отвергнут" if dd > 11.8 else "не отвергнут"}')
            if dd <= 11.8:
                ok.append(nm)
        print(f'   Не отвергнуты: {", ".join(ok) if ok else "никто"}')
        lr = np.array([2 * o['rN'] for o in sample])
        print(f'   (б) M_дин/M_зв = (σ/σ_N)²: медиана {10 ** np.median(lr):.1f}, квартили {10 ** np.percentile(lr, 25):.1f}–{10 ** np.percentile(lr, 75):.1f}; '
              f'разброс log вокруг постоянной {np.std(lr):.3f}, остаток закона E (в log σ²) {np.std([2 * o["rI"] for o in sample]):.3f}')


if __name__ == '__main__':
    main(*sys.argv[1:4])
