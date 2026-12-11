"""Р-220: спутники Галактики и Андромеды при А-163. Правила — sat_rules_2026-12-11.md (коммит 4182bcf)."""
import csv, math, sys
import numpy as np

G = 6.674e-11; MSUN = 1.989e30; PC = 3.0857e16; KPC = 1e3 * PC; MPC = 1e6 * PC
C = 2.998e8; H0 = 73.5e3 / MPC; ASTAR = C * H0
RHO_BAR = 4.1e10  # M☉/Мпк³ (В-556 п. 4)
M_MW, M_M31, M_LMC = 7.0e10, 1.2e11, 3.2e9
FLOOR = 0.05


def xyz(ra, dec, d):
    ra, dec = math.radians(ra), math.radians(dec)
    return np.array([d * math.cos(dec) * math.cos(ra), d * math.cos(dec) * math.sin(ra), d * math.sin(dec)])


P_GC = xyz(266.40499, -28.93617, 8.2)
P_M31 = xyz(10.68471, 41.26875, 776.0)
P_LMC = xyz(80.894, -69.756, 49.6)


def solve(aN, a0, g=0.0, vec=False):
    """a·(1 − e^{−x}) = aN; x = (a+g)/a0 (по числу) или sqrt(a²+g²)/a0 (по векторам, приближённо)."""
    if aN <= 0:
        return 0.0
    xf = (lambda a: math.hypot(a, g) / a0) if vec else (lambda a: (a + g) / a0)
    lo = aN
    hi = aN / (-math.expm1(-xf(aN)))
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if mid * (-math.expm1(-xf(mid))) > aN:
            hi = mid
        else:
            lo = mid
    return math.sqrt(lo * hi)


def host_field(M, Dkpc, a0, cut=True):
    """Поле большой галактики (точка с массой барионов) по закону E без внешнего счёта; обрезка по радиусу нехватки."""
    Rdef = (3 * M / (4 * math.pi * RHO_BAR)) ** (1 / 3) * 1e3  # кпк
    if cut and Dkpc > Rdef:
        return 0.0
    return solve(G * M * MSUN / (Dkpc * KPC) ** 2, a0)


def f(r, k):
    try:
        v = float(r[k])
        return v if math.isfinite(v) else None
    except (ValueError, KeyError, TypeError):
        return None


def load(path):
    rows = list(csv.DictReader(open(path, encoding='utf-8')))
    out = {'sat': [], 'field': []}
    drop = []
    for r in rows:
        t = r['table']
        if t not in ('dwarf_mw', 'dwarf_m31', 'dwarf_local_field'):
            continue
        why = None
        if f(r, 'confirmed_galaxy') != 1:
            why = 'не подтверждена'
        s, em, ep, ul = f(r, 'vlos_sigma'), f(r, 'vlos_sigma_em'), f(r, 'vlos_sigma_ep'), f(r, 'vlos_sigma_ul')
        MV, Re, d = f(r, 'M_V'), f(r, 'rhalf_sph_physical'), f(r, 'distance')
        dgc, dm31 = f(r, 'distance_gc'), f(r, 'distance_m31')
        ra, dec = f(r, 'ra'), f(r, 'dec')
        if why is None and (s is None or em is None or ep is None or ul is not None):
            why = 'нет σ с ошибками'
        if why is None and MV is None:
            why = 'нет M_V'
        if why is None and MV <= -16:
            why = 'M_V ≤ −16'
        if why is None and (Re is None or d is None or ra is None):
            why = 'нет радиуса/расстояния'
        p = xyz(ra, dec, d) if (ra is not None and d is not None) else None
        if why is None:
            if dgc is None: dgc = float(np.linalg.norm(p - P_GC))
            if dm31 is None: dm31 = float(np.linalg.norm(p - P_M31))
            own = dgc if t == 'dwarf_mw' else dm31 if t == 'dwarf_m31' else None
            if own is not None and own < 20:
                why = 'ближе 20 кпк к хозяину'
        if why:
            drop.append((t, r['key'], why))
            continue
        o = dict(key=r['key'], table=t, s=s, es=0.5 * (em + ep), MV=MV, Re=Re, d=d, dgc=dgc, dm31=dm31, p=p,
                 dgc_calc=float(np.linalg.norm(p - P_GC)), dm31_calc=float(np.linalg.norm(p - P_M31)),
                 dlmc=float(np.linalg.norm(p - P_LMC)))
        out['field' if t == 'dwarf_local_field' else 'sat'].append(o)
    return out, drop


def predict(o, model, n=6.0, ups=2.0, mscale=1.0, lmc=False, cut=True):
    a0 = ASTAR / n
    L = 10 ** (-0.4 * (o['MV'] - 4.83))
    r12 = 4 / 3 * o['Re'] * PC
    aN = G * ups * L * MSUN / 2 / r12 ** 2
    if model == 'N':
        a = aN; gext = 0.0
    elif model == 'I':
        a = solve(aN, a0); gext = 0.0
    else:
        gmw = host_field(M_MW * mscale, o['dgc'], a0, cut)
        gm31 = host_field(M_M31 * mscale, o['dm31'], a0, cut)
        glmc = host_field(M_LMC, o['dlmc'], a0, cut) if lmc else 0.0
        if model == 'A':
            gext = gmw + gm31 + glmc
            a = solve(aN, a0, gext)
        else:  # V: модуль векторной суммы полей хозяев, сложение с a в квадратуре
            u1 = (P_GC - o['p']) / np.linalg.norm(P_GC - o['p'])
            u2 = (P_M31 - o['p']) / np.linalg.norm(P_M31 - o['p'])
            u3 = (P_LMC - o['p']) / np.linalg.norm(P_LMC - o['p'])
            gext = float(np.linalg.norm(gmw * u1 + gm31 * u2 + glmc * u3))
            a = solve(aN, a0, gext, vec=True)
    sig = math.sqrt(a * r12 / 3) / 1e3
    return sig, gext, aN, L


def stats(objs, model, **kw):
    r, w = [], []
    for o in objs:
        sp = predict(o, model, **kw)[0]
        rr = math.log10(o['s'] / sp)
        e = o['es'] / (o['s'] * math.log(10))
        r.append(rr); w.append(1 / (e * e + FLOOR * FLOOR))
    r = np.array(r); w = np.array(w)
    return dict(chi2=float(np.sum(w * r * r)), med=float(np.median(r)) if len(r) else float('nan'),
                sd=float(np.std(r)) if len(r) else float('nan'), N=len(r), r=r)


def verdict(dchi, medA):
    if dchi <= -4 and abs(medA) <= 0.1:
        return 'поддерживает'
    if dchi >= 4:
        return 'против'
    return 'не различить'


def main(path):
    data, drop = load(path)
    sats, field = data['sat'], data['field']
    bright = [o for o in sats if o['MV'] <= -7.67]
    faint = [o for o in sats if o['MV'] > -7.67]
    print(f'Данные: {path}')
    print(f'Отобрано спутников {len(sats)} (ярких {len(bright)}, тусклых {len(faint)}); одиночных карликов {len(field)}')
    from collections import Counter
    print('Отброшено (dwarf_mw/m31/local_field):', dict(Counter((t, w) for t, _, w in drop)))
    dd = [abs(o['dgc'] - o['dgc_calc']) for o in sats] + [abs(o['dm31'] - o['dm31_calc']) for o in sats]
    print(f'Сверка расстояний (столбцы против своего пересчёта): макс. расхождение {max(dd):.1f} кпк')
    print()
    print('Поштучно (n = 6, Υ = 2): σ в км/с, g_ext и a_N в м/с²')
    hdr = f"{'key':22s} {'табл':5s} {'logL':>5s} {'Re,пк':>7s} {'D_MW':>6s} {'D_M31':>6s} {'g_ext':>9s} {'a_N':>9s} {'σ_obs':>11s} {'σ_N':>6s} {'σ_I':>6s} {'σ_A':>6s} {'r_I':>6s} {'r_A':>6s}"
    print(hdr)
    for grp, name in ((bright, 'яркие'), (faint, 'тусклые'), (field, 'одиночные (сбоку)')):
        print(f'-- {name}')
        for o in sorted(grp, key=lambda o: o['MV']):
            sN = predict(o, 'N')[0]; sI = predict(o, 'I')[0]
            sA, gext, aN, L = predict(o, 'A')
            print(f"{o['key'][:22]:22s} {o['table'][6:9]:5s} {math.log10(L):5.2f} {o['Re']:7.0f} {o['dgc']:6.0f} {o['dm31']:6.0f} {gext:9.2e} {aN:9.2e} "
                  f"{o['s']:5.1f}±{o['es']:<4.1f} {sN:6.2f} {sI:6.2f} {sA:6.2f} {math.log10(o['s']/sI):+6.2f} {math.log10(o['s']/sA):+6.2f}")
    print()

    def block(title, **kw):
        print(f'== {title}')
        res = {}
        for grp, name in ((bright, 'яркие'), (faint, 'тусклые'), (sats, 'все спутники')):
            line = f'  {name:13s} N={len(grp):3d}'
            for mdl in ('A', 'I', 'N', 'V'):
                s = stats(grp, mdl, **kw)
                res[(name, mdl)] = s
                line += f' | {mdl}: χ²={s["chi2"]:8.1f} мед={s["med"]:+.2f} разб={s["sd"]:.2f}'
            print(line)
        dB = res[('яркие', 'A')]['chi2'] - res[('яркие', 'I')]['chi2']
        dF = res[('тусклые', 'A')]['chi2'] - res[('тусклые', 'I')]['chi2']
        dAll = res[('все спутники', 'A')]['chi2'] - res[('все спутники', 'I')]['chi2']
        v = verdict(dB, res[('яркие', 'A')]['med'])
        print(f'  Δχ²(A−I): яркие {dB:+.1f}, тусклые {dF:+.1f}, все {dAll:+.1f};  Δχ²(V−A) яркие {res[("яркие","V")]["chi2"]-res[("яркие","A")]["chi2"]:+.1f}')
        print(f'  Вердикт по А-163 (яркие): {v}')
        mf = (res[('тусклые', 'A')]['med'], res[('тусклые', 'I')]['med'])
        print(f'  Тусклые: медиана r_A {mf[0]:+.2f}, r_I {mf[1]:+.2f} -> '
              + ('закон E без доматерии в сверхтусклых не проходит при обоих счётах (или они не в равновесии)' if min(mf) > 0.3 else 'правило «> +0,3 при обоих» не выполнено'))
        return v, res

    v_main, res_main = block('Основной: n = 6, Υ = 2, массы хозяев 7,0·10¹⁰ и 1,2·10¹¹, обрезка по радиусу нехватки')
    # ход по g_ext/a_N среди ярких
    q = []
    for o in bright:
        sA, gext, aN, _ = predict(o, 'A')
        sI = predict(o, 'I')[0]
        q.append((gext / aN, math.log10(o['s'] / sA), math.log10(o['s'] / sI)))
    q.sort()
    h = len(q) // 2
    lo, hi = q[:h], q[h:]
    print(f'  Ход у ярких по g_ext/a_N (раздел по медиане {q[h][0]:.2f}): '
          f'малое — мед r_A {np.median([x[1] for x in lo]):+.2f}, r_I {np.median([x[2] for x in lo]):+.2f}; '
          f'большое — мед r_A {np.median([x[1] for x in hi]):+.2f}, r_I {np.median([x[2] for x in hi]):+.2f}')
    print()
    vs = {}
    for title, kw in (('n = 2π', dict(n=2 * math.pi)), ('Υ = 1', dict(ups=1.0)), ('Υ = 3', dict(ups=3.0)),
                      ('массы хозяев ×0,7', dict(mscale=0.7)), ('массы хозяев ×1,3', dict(mscale=1.3)),
                      ('поле БМО по числу', dict(lmc=True)), ('без обрезки по радиусу нехватки', dict(cut=False))):
        vs[title] = block('Вариант: ' + title, **kw)[0]
    print()
    print('Υ = 1 против Υ = 3:', 'вердикт меняется -> ЗАВИСИТ ОТ Υ' if vs['Υ = 1'] != vs['Υ = 3'] else 'вердикт тот же')
    print()
    print('== Сбоку: одиночные карлики (газ не учтён)')
    for mdl in ('A', 'I', 'N'):
        s = stats(field, mdl)
        print(f'  {mdl}: N={s["N"]} χ²={s["chi2"]:.1f} мед={s["med"]:+.2f} разб={s["sd"]:.2f}')


if __name__ == '__main__':
    main(sys.argv[1])
