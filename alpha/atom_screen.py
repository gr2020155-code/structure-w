# Заслонение — цепочка сдвигов одной внутренней части (В-525), шаг (а): α₁ внутренних частей.
# Правила: atom_screen_rules_2026-12-09.md. Ядро, сетка, места и угловые множители — как в atom_delay.py (Р-203).
# Внутренняя часть в слабом поле f(r)·C¹₀ (f = r). Сдвиг каждой внутренней петли a в канал ℓ′:
#   (F_ℓ′ − ε_a) δφ_aℓ′ = −f φ_a − [δJ φ_a]_ℓ′ + [δK φ_a]_ℓ′,  без занятых мест (В-518 п. 5),
# где δJ — поле сдвинутой внутренней части (прямая часть цепочки, п. 2–3), δK — переставленный член в нём (п. 4; при b = a —
# притяжение сдвинутого электрона к своему пустому месту, п. 5). Варианты: П-Н — без δJ и δK; П-С — только δJ (как Р-202); Ц — δJ и δK.
import sys, os, time
import numpy as np

N_ARG = sys.argv[1] if len(sys.argv) > 1 else '2500'
MODE_S = sys.argv[2] if len(sys.argv) > 2 else 'all'
ONLY_S = sys.argv[3].split(',') if len(sys.argv) > 3 and sys.argv[3] != '-' else None
here = os.path.dirname(os.path.abspath(__file__))
sys.argv = ['atom_delay.py', N_ARG, 'none', '-', '1e30', '3']
exec(open(os.path.join(here, 'atom_delay.py'), encoding='utf-8').read())

KF = 1  # мультиполь поля


def cme(lp, l, m, k=KF):
    """⟨ℓ′ m|C^k_0|ℓ m⟩"""
    return np.sqrt(4 * np.pi / (2 * k + 1)) * (-1) ** m * gnt(lp, -m, k, 0, l, m)


def chans(l, k=KF):
    return [lp for lp in range(abs(l - k), l + k + 1) if (l + k + lp) % 2 == 0 and tj2(l, k, lp) > 0]


def coefs(la, lp, lb, lpp, Kmax=8):
    """множители δJ (D), δK член 1 (X1: δφ_b·Y[φ_b, φ_a]) и член 2 (X2: φ_b·Y[δφ_b, φ_a]) для уравнения петли (a, ℓ′)
    от сдвига петли b в канале ℓ″; по каждому m_a — для проверки, что от m_a не зависит"""
    out = []
    for ma in range(-la, la + 1):
        ca = cme(lp, la, ma)
        if abs(ca) < 1e-12:
            continue
        D, X1, X2 = {}, {}, {}
        for K in range(0, Kmax + 1):
            d = x1 = x2 = 0.0
            for mb in range(-lb, lb + 1):
                cb = cme(lpp, lb, mb)
                if cb == 0.0:
                    continue
                d += 2 * cb * (ang(K, lp, ma, lpp, mb, la, ma, lb, mb) + ang(K, lp, ma, lb, mb, la, ma, lpp, mb))
                x1 += cb * ang(K, lp, ma, lb, mb, lpp, mb, la, ma)
                x2 += cb * ang(K, lp, ma, lpp, mb, lb, mb, la, ma)
            if abs(d) > 1e-13:
                D[K] = d / ca
            if abs(x1) > 1e-13:
                X1[K] = x1 / ca
            if abs(x2) > 1e-13:
                X2[K] = x2 / ca
        out.append((D, X1, X2))
    spread = 0.0
    for o in out[1:]:
        for i in range(3):
            for K in set(o[i]) | set(out[0][i]):
                spread = max(spread, abs(o[i].get(K, 0.0) - out[0][i].get(K, 0.0)))
    return out[0], spread


def Y(K, f, g):
    return h * (gk(K) @ (B * f * g))


def polar(core, Ef, ph_f, bas, variant, tol=1e-9, maxit=400, f=None):
    f = rr if f is None else f
    pairs = [(a, lp) for a in core for lp in chans(a[1])]
    C, spread = {}, 0.0
    for (a, lp) in pairs:
        for (b, lpp) in pairs:
            C[(a, lp, b, lpp)], s = coefs(a[1], lp, b[1], lpp)
            spread = max(spread, s)
    Ystat = {}
    for (a, lp) in pairs:
        for (b, lpp) in pairs:
            for K in C[(a, lp, b, lpp)][1]:
                if (b, a, K) not in Ystat:
                    Ystat[(b, a, K)] = Y(K, ph_f[b], ph_f[a])
    dphi = {p: np.zeros(N) for p in pairs}
    alpha_old, it_done = None, -1
    for it in range(maxit):
        new = {}
        Yd = {}
        if variant in ('П-С', 'Ц'):
            for (b, lpp) in pairs:
                Yd[(b, lpp)] = Y(KF, dphi[(b, lpp)], ph_f[b])
        for (a, lp) in pairs:
            src = f * ph_f[a]
            if variant in ('П-С', 'Ц'):
                for (b, lpp) in pairs:
                    D, X1, X2 = C[(a, lp, b, lpp)]
                    if KF in D:
                        src = src + D[KF] * Yd[(b, lpp)] * ph_f[a]
                    if variant == 'Ц':
                        for K, x in X1.items():
                            src = src - x * Ystat[(b, a, K)] * dphi[(b, lpp)]
                        for K, x in X2.items():
                            src = src - x * Y(K, dphi[(b, lpp)], ph_f[a]) * ph_f[b]
            e, V, nocc = bas[lp]
            c = V.T @ (-(B * src))
            c[:nocc] = 0.0
            c[nocc:] /= (e[nocc:] - Ef[a])
            new[(a, lp)] = V @ c
        mix = 1.0 if (it == 0 or variant == 'П-Н') else 0.5
        dphi = {p: mix * new[p] + (1 - mix) * dphi[p] for p in pairs}
        alpha = -2 * sum(2 * (2 * a[1] + 1) * (2 * lp + 1) * tj2(a[1], KF, lp) / (2 * KF + 1) * h * np.sum(B * f * ph_f[a] * dphi[(a, lp)])
                         for (a, lp) in pairs)
        if variant == 'П-Н':
            return alpha, 0, spread
        if alpha_old is not None and abs(alpha - alpha_old) < tol * abs(alpha):
            it_done = it
            break
        alpha_old = alpha
    return alpha, it_done, spread


cores_ion = {'Na+': (11, 'Ne'), 'K+': (19, 'Ar'), 'Ca2+': (20, 'Ar'), 'Sc3+': (21, 'Ar'), 'Ti4+': (22, 'Ar'),
             'Rb+': (37, 'Kr'), 'Sr2+': (38, 'Kr'), 'Y3+': (39, 'Kr'), 'Zr4+': (40, 'Kr'),
             'Cs+': (55, 'Xe'), 'Ba2+': (56, 'Xe'), 'La3+': (57, 'Xe'), 'Ce4+': (58, 'Xe')}
# измерено по спектрам (обзор Mitroy, Safronova, Clark, arXiv:1004.3567, табл. IV, «Expt. SA»); берём значение с наименьшей ошибкой
meas = {'Na+': (1.0015, 0.0015, '0,978(10); 1,0015(15); 0,9980(33)'), 'K+': (5.47, 0.05, '5,47(5)'), 'Rb+': (9.0, None, '9,0 (без ошибки)'),
        'Cs+': (15.644, 0.005, '15,544(30); 15,759; 15,644(5)'), 'Ca2+': (3.26, 0.03, '3,26(3)')}
# официальный расчёт RRPA (там же, ссылка [50]) — мост, только для сведения
rrpa = {'He': 1.322, 'Ne': 2.38, 'Ar': 10.77, 'Kr': 16.47, 'Xe': 26.97, 'Na+': 0.9457, 'K+': 5.457, 'Rb+': 9.076, 'Cs+': 15.81,
        'Ca2+': 3.254, 'Sr2+': 5.813, 'Ba2+': 10.61}

if MODE_S in ('check', 'all'):
    print(f'сетка N = {N}; поле f = r (k = 1)')
    for name, Z, core in (('He', 2, [(1, 0)]), ('Ne', 10, cores['Ne']), ('Ar', 18, cores['Ar'])):
        t0 = time.time()
        q, Ef, ph_f, itf, cf, bas, ov = prepare(Z, core)
        res = {v: polar(core, Ef, ph_f, bas, v) for v in ('П-Н', 'П-С', 'Ц')}
        print(f'  {name}: П-Н {res["П-Н"][0]:.4f}, П-С {res["П-С"][0]:.4f} (итераций {res["П-С"][1]}), Ц {res["Ц"][0]:.4f} (итераций {res["Ц"][1]}); '
              f'RRPA {rrpa[name]} (отношение {res["Ц"][0] / rrpa[name]:.4f}); разброс множителей по m {max(r[2] for r in res.values()):.1e}; '
              f'{time.time() - t0:.0f} с', flush=True)
    # прямая часть цепочки против Р-202 (там П-Н и П-С уже посчитаны): Na⁺ и Cs⁺, без варианта Ц
    for ion, ref in (('Na+', (0.834, 0.706)), ('Cs+', (17.233, 10.902))):
        Z, cname = cores_ion[ion]
        core = cores[cname]
        q, Ef, ph_f, itf, cf, bas, ov = prepare(Z, core)
        a0 = polar(core, Ef, ph_f, bas, 'П-Н')[0]
        a1, it1, _ = polar(core, Ef, ph_f, bas, 'П-С')
        print(f'  {ion} против Р-202: П-Н {a0:.4f} ({ref[0]}), П-С {a1:.4f} ({ref[1]}; итераций {it1})', flush=True)

if MODE_S in ('run', 'all'):
    print('\n=== α₁ внутренних частей: П-Н (без цепочки, Р-202), П-С (цепочка, только прямая часть, Р-202), Ц (цепочка с переставленным членом, В-525)')
    rows = {}
    for ion, (Z, cname) in cores_ion.items():
        if ONLY_S and ion not in ONLY_S:
            continue
        t0 = time.time()
        core = cores[cname]
        q, Ef, ph_f, itf, cf, bas, ov = prepare(Z, core)
        res = {v: polar(core, Ef, ph_f, bas, v) for v in ('П-Н', 'П-С', 'Ц')}
        rows[ion] = {v: r[0] for v, r in res.items()}
        ms = f'измерено {meas[ion][0]} ({meas[ion][2]})' if ion in meas else 'измерения нет'
        rr_ = f'; RRPA {rrpa[ion]}' if ion in rrpa else ''
        print(f'  {ion}: П-Н {res["П-Н"][0]:.4f}, П-С {res["П-С"][0]:.4f} ({res["П-С"][1]}), Ц {res["Ц"][0]:.4f} ({res["Ц"][1]}); {ms}{rr_}; '
              f'ядро {itf} итер.{"" if cf else " НЕ СОШЛОСЬ"}, совпадение {ov:.6f}; {time.time() - t0:.0f} с', flush=True)
    print()
    have = [i for i in rows if i in meas]
    for v in ('П-Н', 'П-С', 'Ц'):
        dev = [rows[i][v] / meas[i][0] - 1 for i in have]
        print(f'  мерка 1 — {v}: среднее |α₁ / измерено − 1| = {np.mean(np.abs(dev)):.3f}; ' + ', '.join(f'{i} {d:+.3f}' for i, d in zip(have, dev)))
    m1 = np.mean([abs(rows[i]['Ц'] / meas[i][0] - 1) for i in have])
    print(f'  мерка 1 (Ц): {"цепочка даёт α₁" if m1 < 0.03 else ("близко" if m1 < 0.08 else "нет")}')
    sel = [i for i in have if abs(meas[i][0] / rows[i]['П-Н'] - 1) > 0.02]
    ok = [i for i in sel if np.sign(rows[i]['Ц'] - rows[i]['П-Н']) == np.sign(meas[i][0] - rows[i]['П-Н'])]
    print(f'  мерка 2 — направление Ц против П-Н совпадает с направлением измерения (где измерено отличается от П-Н больше 2 %): '
          f'{len(ok)} из {len(sel)} ({", ".join(sel)}) — {"да" if len(ok) == len(sel) and sel else "нет"}')
    print('  сведения — без измерения (RRPA, мост): ' + ', '.join(f'{i} Ц {rows[i]["Ц"]:.3f}' + (f' (RRPA {rrpa[i]})' if i in rrpa else '')
                                                    for i in rows if i not in meas))
