# Поправка на скорость у внутренних петель (В-528). Правила: atom_speed_rules_2026-12-10.md.
# Ядро, сетка, места — как в atom_delay.py (Р-203); α₁ — polar() из atom_screen.py (Р-204); Ш — из вывода Р-205 (atom_screen2_output.txt).
# h_ск = −(α²/8)p⁴ + (α²/8)∇²V — те же два члена, что в К2 (Р-201); член момента в заполненной оболочке гасится (В-528 п. 2).
# Внутренняя часть перестраивается целиком (В-528 п. 3): согласованно, с полем и обменом, F_ℓ + λ·h_ск в наборе «занятые петли + места ниже ET».
# Нужен только первый порядок по α²: центральная разность по λ = ±LAM0 (члены λ² у p⁴ зависят от верха набора).
# Внешний электрон: Δε_v = ⟨v|F_ℓv(новая внутренняя часть) − F_ℓv(старая)|v⟩ — прямой и переставленный, на петле Р-200; его собственная поправка — К2, как была.
import sys, os, time, re
import numpy as np

N_ARG = sys.argv[1] if len(sys.argv) > 1 else '2500'
MODE_V = sys.argv[2] if len(sys.argv) > 2 else 'all'
ONLY_V = sys.argv[3].split(',') if len(sys.argv) > 3 and sys.argv[3] != '-' else None
ET = float(sys.argv[4]) if len(sys.argv) > 4 else 5000.0     # верх набора мест, ат. ед.
LAM0 = float(sys.argv[5]) if len(sys.argv) > 5 else 0.1      # шаг по λ для центральной разности
here = os.path.dirname(os.path.abspath(__file__))
sys.argv = ['atom_screen.py', N_ARG, 'none']
exec(open(os.path.join(here, 'atom_screen.py'), encoding='utf-8').read())


def fock_c(Z, l, core, ph, q):
    """то же, что fock() из atom_exchange.py, с готовыми ядрами gk"""
    Vd = -Z / rr + sum(q[t] * u_of_phi(ph[t]) for t in core)
    F = np.zeros((N, N))
    i = np.arange(N)
    F[i, i] = diag_of(l, Vd)
    F[i[:-1], i[1:]] = OFF
    F[i[1:], i[:-1]] = OFF
    lmax = max(t[1] for t in core)
    for kk in range(0, l + lmax + 1):
        rows = [np.sqrt((2 * t[1] + 1) * tj2(l, kk, t[1]) * h) * B * ph[t] for t in core if (2 * t[1] + 1) * tj2(l, kk, t[1]) > 0]
        if rows:
            Am = np.array(rows)
            F -= (Am.T @ Am) * gk(kk)
    return F


def wmat(P, l):
    """w = −φ_xx + (ℓ+½)²φ по столбцам — тот же разностный шаблон, что p4() в atom_relat.py; p²P = r^(−3/2)·w"""
    w = (2 * P - np.roll(P, 1, 0) - np.roll(P, -1, 0)) / h ** 2 + (l + 0.5) ** 2 * P
    w[0] = (2 * P[0] - P[0] * np.exp(-(l + 0.5) * h) - P[1]) / h ** 2 + (l + 0.5) ** 2 * P[0]
    w[-1] = (2 * P[-1] - P[-2]) / h ** 2 + (l + 0.5) ** 2 * P[-1]
    return w


def hsk(Vs, l, Z, rho4):
    """матрица h_ск в наборе Vs (VᵀBV = 1): −(α²/8)⟨p⁴⟩ + (α²/8)(Z·R(0)R(0) у s − ⟨4πρ⟩) — как corrections() Р-201 без члена момента"""
    W = wmat(Vs, l)
    M = -AL ** 2 / 8 * (W.T @ (W / (rr ** 2)[:, None]))
    M -= AL ** 2 / 8 * (Vs.T @ (Vs * (B * rho4)[:, None]))
    if l == 0:
        R0 = Vs[0] / np.sqrt(h) / np.sqrt(rr[0]) * (1 + Z * rr[0])
        M += AL ** 2 / 8 * Z * np.outer(R0, R0)
    return (M + M.T) / 2


def subspace(bas, l, Et):
    e, V, nocc = bas[l]
    keep = (np.arange(len(e)) < nocc) | (e < Et)
    return V[:, keep], int(nocc)


def speed_core(Z, core, q, Ef, ph_f, bas, lam, Et, relax=True, tol=1e-11, maxit=400):
    """внутренняя часть с λ·h_ск: согласованно (relax, цепочка) или одним шагом в старом поле (без цепочки)"""
    rho4 = sum(q[t] * ph_f[t] ** 2 for t in core) / rr
    ls = sorted(set(t[1] for t in core))
    Sb = {l: subspace(bas, l, Et) for l in range(LMAX + 1)}
    Hs = {l: hsk(Sb[l][0], l, Z, rho4) for l in Sb}
    ph, E = dict(ph_f), dict(Ef)
    Fold, it, dE = {}, 0, 0.0
    for it in range(maxit):
        newph, dE = {}, 0.0
        for l in ls:
            Vs = Sb[l][0]
            Fm = Vs.T @ fock_c(Z, l, core, ph, q) @ Vs + lam * Hs[l]
            Fm = (Fm + Fm.T) / 2
            if l in Fold:
                Fm = 0.5 * Fm + 0.5 * Fold[l]
            Fold[l] = Fm
            e, C = np.linalg.eigh(Fm)
            for i, t in enumerate(sorted([t for t in core if t[1] == l])):
                v = Vs @ C[:, i] / np.sqrt(h)
                if h * np.sum(B * v * ph_f[t]) < 0:
                    v = -v
                newph[t] = v
                dE = max(dE, abs(e[i] - E[t]) / abs(e[i]))
                E[t] = e[i]
        ph = newph
        if not relax:
            break
        if it > 1 and dE < tol:
            break
    return dict(ph=ph, E=E, Sb=Sb, Hs=Hs, it=it, dE=dE)


def outer_shift(Z, core, q, ph_f, ph_new, bas, nv, lv):
    V = bas[lv][1][:, nv - lv - 1]
    return float(V @ ((fock_c(Z, lv, core, ph_new, q) - fock_c(Z, lv, core, ph_f, q)) @ V))


def alpha_lam(Z, core, q, sc, lam):
    """α₁ (вариант Ц Р-204) на внутренней части с λ·h_ск: места каналов — из F_ℓ(новая часть) + λ·h_ск в том же наборе"""
    basl, phl, El = {}, {}, {}
    for l in range(LMAX + 1):
        Vs, nocc = sc['Sb'][l]
        Fm = Vs.T @ fock_c(Z, l, core, sc['ph'], q) @ Vs + lam * sc['Hs'][l]
        e, C = np.linalg.eigh((Fm + Fm.T) / 2)
        basl[l] = (e, Vs @ C, nocc)
        for i, t in enumerate(sorted([t for t in core if t[1] == l])):
            v = basl[l][1][:, i] / np.sqrt(h)
            phl[t] = v if h * np.sum(B * v * sc['ph'][t]) > 0 else -v
            El[t] = e[i]
    return polar(core, El, phl, basl, 'Ц')[0]


def first_order(Z, core, q, Ef, ph_f, bas, states, Et, lam0, relax=True, with_alpha=False):
    """первый порядок по α²: (X(+λ0) − X(−λ0)) / (2λ0) для сдвигов внешних мест (и α₁)"""
    res, al, info = {}, {}, []
    for s in (+1, -1):
        t0 = time.time()
        sc = speed_core(Z, core, q, Ef, ph_f, bas, s * lam0, Et, relax)
        res[s] = {st: outer_shift(Z, core, q, ph_f, sc['ph'], bas, *st) for st in states}
        if with_alpha:
            al[s] = alpha_lam(Z, core, q, sc, s * lam0)
        info.append((sc['it'], sc['dE'], time.time() - t0))
    d = {st: (res[1][st] - res[-1][st]) / (2 * lam0) for st in states}
    da = (al[1] - al[-1]) / (2 * lam0) if with_alpha else None
    return d, da, info


ion_of = {'Na': 'Na+', 'K': 'K+', 'Ca+': 'Ca2+', 'Sc2+': 'Sc3+', 'Ti3+': 'Ti4+', 'Rb': 'Rb+', 'Sr+': 'Sr2+', 'Y2+': 'Y3+', 'Zr3+': 'Zr4+',
          'Cs': 'Cs+', 'Ba+': 'Ba2+', 'La2+': 'La3+', 'Ce3+': 'Ce4+'}

# ---------- проверки метода ----------
if MODE_V in ('check', 'all'):
    print(f'сетка N = {N}; ℓ мест до {LMAX}; α = 1/{1 / AL:.6f}')
    # (1) матрица h_ск против corrections() Р-201 на той же петле и против Дирака до (αZ)⁴ (у p — среднее по j: член момента не берём)
    for Zt in (1, 55):
        out = []
        for k, l in ((1, 0), (2, 0), (2, 1), (3, 2)):
            e, ph = local_state(-Zt / rr, k, l, -Zt * Zt / (2 * k * k) * 1.001)
            M = hsk((ph * np.sqrt(h))[:, None], l, Zt, np.zeros(N))[0, 0]
            mv, dar, so = corrections(Zt, ph, l)
            dr = dirac4(Zt, k, 0.5) if l == 0 else ((l + 1) * dirac4(Zt, k, l + 0.5) + l * dirac4(Zt, k, l - 0.5)) / (2 * l + 1)
            out.append(f'{k}{letters[l]}: против Р-201 {abs(M / (mv + dar) - 1):.1e}, против Дирака {abs(M / dr - 1):.1e}')
        print(f'  Z = {Zt}: ' + '; '.join(out), flush=True)
    tests = {'Na': (11, 'Ne', [(4, 0), (4, 2)]), 'Cs': (55, 'Xe', [(7, 0), (6, 2), (5, 3)])}
    for sys_, (Z, cname, tv) in tests.items():
        t0 = time.time()
        core = cores[cname]
        q, Ef, ph_f, itf, cf, bas, ov = prepare(Z, core)
        print(f'\n  {sys_}: ядро {time.time() - t0:.0f} с', flush=True)
        # (2) λ = 0: набор возвращает ту же внутреннюю часть
        sc0 = speed_core(Z, core, q, Ef, ph_f, bas, 0.0, 2000.0)
        print(f'   λ = 0: уровни внутренних петель против Р-203 — до {max(abs(sc0["E"][t] / Ef[t] - 1) for t in core):.1e}; '
              f'сдвиг пробного места {max(abs(outer_shift(Z, core, q, ph_f, sc0["ph"], bas, *st)) for st in tv) * HC:.1e} см⁻¹; итераций {sc0["it"]}', flush=True)
        # (3) сходимость по верху набора; (4) линейность по λ; (5) без цепочки (сведения)
        runs = [(500.0, LAM0, True), (1000.0, LAM0, True), (2000.0, LAM0, True), (5000.0, LAM0, True), (2000.0, 3 * LAM0, True), (2000.0, LAM0, False)]
        for Et, lam0, relax in runs:
            d, da, info = first_order(Z, core, q, Ef, ph_f, bas, tv, Et, lam0, relax, with_alpha=(sys_ == 'Cs' and relax and lam0 == LAM0 and Et >= 1000))
            lab = f'верх {Et:g}, λ0 = {lam0:g}' + ('' if relax else ', без цепочки')
            sa = f'; α₁ {ion_of[sys_]}: сдвиг {da:+.4f}' if da is not None else ''
            print(f'   {lab}: ' + ', '.join(f'{nv}{letters[lv]} {d[(nv, lv)] * HC:+8.2f}' for nv, lv in tv) + f' см⁻¹{sa}; '
                  f'итераций {info[0][0]}/{info[1][0]}, невязка {max(i[1] for i in info):.0e}; {sum(i[2] for i in info):.0f} с', flush=True)
        if sys_ == 'Cs':
            sc0 = speed_core(Z, core, q, Ef, ph_f, bas, 0.0, 2000.0)
            print(f'   α₁ Cs⁺ при λ = 0 в наборе ниже 2000: {alpha_lam(Z, core, q, sc0, 0.0):.4f} (Р-204, все места: 16,1207)', flush=True)
    # (6) La²⁺ — только отношения (5d и 4f входят в мерки)
    t0 = time.time()
    core = cores['Xe']
    q, Ef, ph_f, itf, cf, bas, ov = prepare(57, core)
    tv = [(5, 2), (4, 3)]
    resL = {}
    for Et in (500.0, 1000.0, 2000.0, 5000.0):
        resL[Et] = first_order(57, core, q, Ef, ph_f, bas, tv, Et, LAM0)[0]
    for st in tv:
        print(f'  La2+ {st[0]}{letters[st[1]]}: сдвиг при верхе 500 / 1000 / 2000 к верху 5000: ' +
              ', '.join(f'{resL[Et][st] / resL[5000.0][st]:.4f}' for Et in (500.0, 1000.0, 2000.0)), flush=True)
    print(f'  La2+: {time.time() - t0:.0f} с')

# ---------- счёт ----------
MEAS2 = [('Ca+', '3d'), ('Sc2+', '3d'), ('Ti3+', '3d'), ('Sr+', '4d'), ('Y2+', '4d'), ('Zr3+', '4d'),
         ('Ba+', '5d'), ('La2+', '5d'), ('Ce3+', '5d'), ('La2+', '4f'), ('Ce3+', '4f')]
ROWS = {'3d': [('Ca+', '3d'), ('Sc2+', '3d'), ('Ti3+', '3d')], '4d': [('Sr+', '4d'), ('Y2+', '4d'), ('Zr3+', '4d')],
        '5d': [('Ba+', '5d'), ('La2+', '5d'), ('Ce3+', '5d')]}
if MODE_V in ('run', 'all'):
    # Ш (Р-205) — из его вывода (atom_screen2_output.txt, коммит 738a9ff), с точностью 1 см⁻¹; α₁ Ц (Р-204) — из atom_screen_output.txt
    prevS, cur = {}, None
    for line in open(os.path.join(here, 'atom_screen2_output.txt'), encoding='utf-8').read().split('\n'):
        mm = re.match(r'^  (\S+): размер цепочки', line)
        if mm:
            cur = mm.group(1)
            continue
        mm = re.match(r'^    Ш\s*: нижнее (\S+); ионизация\s+(-?\d+) \(\s*-?\d+\); над нижним: (.*)$', line)
        if mm and cur:
            prevS[cur] = {s_: -int(mm.group(2)) + int(v_) for s_, v_ in re.findall(r'(\d[spdf])\s+(-?\d+) \(\s*-?\d+\)', mm.group(3))}
    aC = {}
    for line in open(os.path.join(here, 'atom_screen_output.txt'), encoding='utf-8').read().split('\n'):
        mm = re.match(r'^  (\S+): П-Н [\d.]+, П-С [\d.]+ \(\d+\), Ц ([\d.]+)', line)
        if mm:
            aC[mm.group(1)] = float(mm.group(2))
    print(f'\n=== С — Ш (Р-205) + поправка на скорость внутренних петель первым порядком (В-528); набор мест ниже {ET:g} ат. ед., λ0 = {LAM0:g}')
    keys = ('Ш', 'С')
    rat = {kk: [] for kk in keys}
    r2 = {kk: {} for kk in keys}
    other = {kk: [] for kk in keys}
    match = {kk: 0 for kk in keys}
    ncase = 0
    alC = {}
    for sys_, (Z, cname, lev, lim) in data.items():
        if ONLY_V and sys_ not in ONLY_V:
            continue
        t0 = time.time()
        core = cores[cname]
        q, Ef, ph_f, itf, cf, bas, ov = prepare(Z, core)
        states = list(outer[cname])
        d, da, info = first_order(Z, core, q, Ef, ph_f, bas, states, ET, LAM0, True, with_alpha=True)
        d0, _, info0 = first_order(Z, core, q, Ef, ph_f, bas, states, ET, LAM0, False)
        ion = ion_of[sys_]
        alC[ion] = (aC[ion], aC[ion] + da)
        res = {'Ш': dict(prevS[sys_]), 'С': {}}
        lines = []
        for nv, lv in states:
            nm = f'{nv}{letters[lv]}'
            res['С'][nm] = prevS[sys_][nm] + d[(nv, lv)] * HC
            lines.append(f'    {nm}: сдвиг {d[(nv, lv)] * HC:+8.1f} см⁻¹ (без цепочки {d0[(nv, lv)] * HC:+8.1f})')
        low_d = min(lev, key=lambda s: lev[s])
        ms = f'; измерено {meas[ion][0]}' if ion in meas else ''
        rs = f'; RRPA {rrpa[ion]}' if ion in rrpa else ''
        print(f'\n  {sys_}: α₁ {ion} Ц {aC[ion]:.4f} → {aC[ion] + da:.4f} (сдвиг {da:+.4f}){ms}{rs}; итераций {info[0][0]}/{info[1][0]}, '
              f'невязка {max(i[1] for i in info):.0e}; нижнее по данным {low_d}, предел {lim:.0f}; {time.time() - t0:.0f} с')
        for l in lines:
            print(l)
        for kk in keys:
            Eo = res[kk]
            low = min(Eo, key=lambda s: Eo[s])
            rel = ', '.join(f'{s} {Eo[s] - Eo[low]:8.0f} ({lev[s] - lev[low_d]:8.0f})' for s in lev)
            dl = []
            for s in lev:
                kq = int(s[0])
                dm = depth(Eo[s], kq, qch[sys_])
                ddat = depth(-lim + lev[s], kq, qch[sys_])
                dl.append(f'{s} {ddat / dm:.3f}' if abs(dm) > 1000 else f'{s} {ddat - dm:+.0f}см')
                if s[1] == 's':
                    rat[kk].append((sys_, ddat / dm - 1))
                elif (sys_, s) in MEAS2:
                    r2[kk][(sys_, s)] = ddat / dm
                elif abs(dm) > 1000:
                    other[kk].append(f'{sys_} {s} {ddat / dm:.3f}')
            print(f'    {kk}: нижнее {low}; ионизация {-Eo[low]:8.0f} ({lim:8.0f}); над нижним: {rel}')
            print(f'       глубина данные / модель: ' + ', '.join(dl))
            if sys_ != 'Na':
                match[kk] += (low == low_d)
        if sys_ != 'Na':
            ncase += 1
        sys.stdout.flush()
    print()
    m1 = {}
    for kk in keys:
        v = np.array([x for _, x in rat[kk]])
        m1[kk] = np.mean(np.abs(v))
        print(f'  мерка 1 — {kk}: среднее (s − 1) {v.mean():+.4f}, среднее |s − 1| {m1[kk]:.4f}; наименьшее {1 + v.min():.3f} ({rat[kk][int(v.argmin())][0]}), '
              f'наибольшее {1 + v.max():.3f} ({rat[kk][int(v.argmax())][0]})')
    v = np.array([x for _, x in rat['С']])
    if v.min() >= -0.01 and v.max() <= 0.01:
        verdict1 = 'закрывает s до 1 %'
    elif m1['С'] < m1['Ш']:
        verdict1 = 'лучше'
    else:
        verdict1 = 'не лучше'
    print(f'  мерка 1 (С): {verdict1}')
    sS, sC = dict(rat['Ш']), dict(rat['С'])
    away = [s_ for s_ in ('Rb', 'Cs') if s_ in sC and sC[s_] > sS[s_]]
    print(f'  мерка 1б — s нейтральных Rb и Cs уходит от 1 (отношение растёт): {", ".join(f"{s_} {1 + sS[s_]:.3f} → {1 + sC[s_]:.3f}" for s_ in ("Rb", "Cs") if s_ in sC)} — '
          f'{"да" if len(away) == 2 else "нет"}; Cs дальше 1 % — {"да" if "Cs" in sC and sC["Cs"] > 0.01 else "нет"}')
    m2 = {}
    for kk in keys:
        vals = r2[kk]
        m2[kk] = np.mean([abs(x - 1) for x in vals.values()])
        print(f'  мерка 2 — {kk}: среднее |d, f − 1| по {len(vals)} {m2[kk]:.4f}; ' + ', '.join(f'{a} {b} {x:.3f}' for (a, b), x in vals.items()))
    if r2['С'] and all(abs(x - 1) <= 0.03 for x in r2['С'].values()):
        verdict2 = 'закрывает d, f до 3 %'
    elif m2['С'] <= 0.5 * m2['Ш']:
        verdict2 = 'уменьшает остаток вдвое и больше'
    elif m2['С'] < m2['Ш']:
        verdict2 = 'уменьшает'
    else:
        verdict2 = 'нет'
    print(f'  мерка 2 (С): {verdict2}')
    sh = {g: np.mean([r2['С'][p] - r2['Ш'][p] for p in ps if p in r2['С']]) for g, ps in ROWS.items()}
    rem = {kk: {g: np.mean([1 - r2[kk][p] for p in ps if p in r2[kk]]) for g, ps in ROWS.items()} for kk in keys}
    ok3 = sh['5d'] > sh['4d'] > sh['3d'] > 0
    print(f'  мерка 3 — сдвиг отношения d по рядам (С − Ш): 3d {sh["3d"]:+.4f}, 4d {sh["4d"]:+.4f}, 5d {sh["5d"]:+.4f}; 5d > 4d > 3d > 0 — {"да" if ok3 else "нет"}; '
          f'средний остаток d по рядам: Ш {", ".join(f"{g} {rem["Ш"][g]:.3f}" for g in ROWS)}; С {", ".join(f"{g} {rem["С"][g]:.3f}" for g in ROWS)}')
    have = [i for i in alC if i in meas]
    dC = [alC[i][0] / meas[i][0] - 1 for i in have]
    dS = [alC[i][1] / meas[i][0] - 1 for i in have]
    print(f'  мерка 4 — α₁ против измеренного: Ц {np.mean(np.abs(dC)):.4f} ({", ".join(f"{i} {x:+.3f}" for i, x in zip(have, dC))}); '
          f'С {np.mean(np.abs(dS)):.4f} ({", ".join(f"{i} {x:+.3f}" for i, x in zip(have, dS))})')
    better = np.mean(np.abs(dS)) < np.mean(np.abs(dC)) and ('Cs+' in alC and abs(alC['Cs+'][1] - meas['Cs+'][0]) < abs(alC['Cs+'][0] - meas['Cs+'][0]))
    print(f'  мерка 4 (С): {"лучше" if better else "не лучше"}')
    print('  сведения — α₁ против RRPA (мост): ' + ', '.join(f'{i} Ц {alC[i][0] / rrpa[i]:.4f} → С {alC[i][1] / rrpa[i]:.4f}' for i in alC if i in rrpa))
    print(f'  мерка 5 — нижнее место против данных (из {ncase}): ' + ', '.join(f'{kk} {match[kk]}' for kk in keys))
    print('  сведения — прочие места (С): ' + ', '.join(other['С']))
