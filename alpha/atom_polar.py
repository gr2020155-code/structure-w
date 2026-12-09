# Подстройка внутренней части под внешний электрон (В-521). Правила: atom_polar_rules_2026-12-09.md (коммит e0f4e16).
# Ядро, сетка, внешний электрон и поправка К2 — как в atom_exchange.py и atom_relat.py (Р-200, Р-201).
# Внешний электрон — точечный заряд в R; сдвиг каждой внутренней петли в его поле по мультиполям k = 1, 2, 3
# без занятых мест; П-Н — без поля самого сдвига, П-С — согласованно с прямым полем сдвига. V(R) = Σ_k E₂(R).
import sys, os, time
import numpy as np
from scipy.linalg import eigh

N_ARG = sys.argv[1] if len(sys.argv) > 1 else '2500'
MODE_P = sys.argv[2] if len(sys.argv) > 2 else 'all'
ONLY_P = sys.argv[3].split(',') if len(sys.argv) > 3 else None
here = os.path.dirname(os.path.abspath(__file__))
sys.argv = ['atom_relat.py', N_ARG, 'none']
exec(open(os.path.join(here, 'atom_relat.py'), encoding='utf-8').read())

KS = (1, 2, 3)
RG = np.exp(np.linspace(np.log(0.02), np.log(40.0), 70))
NR = len(RG)
GK = {k: np.exp(-k * ABSD - XMAX) for k in KS}
IDX = np.arange(N)


def ext_fields(k):
    cols = [np.minimum(rr, R) ** k / np.maximum(rr, R) ** (k + 1) for R in RG]
    cols.append(rr ** k)  # поле r^k — для α_k
    return np.array(cols).T


def ham(l, V):
    F = np.zeros((N, N))
    F[IDX, IDX] = diag_of(l, V)
    F[IDX[:-1], IDX[1:]] = OFF
    F[IDX[1:], IDX[:-1]] = OFF
    return F


def channel_basis(F):
    C = 1 / rr
    e, U = eigh(C[:, None] * F * C[None, :])
    return e, C[:, None] * U  # Vᵀ B V = 1


def response(core, q, ph, E, basis, k, coupled, tol=1e-7, maxit=300):
    W = ext_fields(k)
    pairs = []
    for c in core:
        for lp in range(abs(c[1] - k), c[1] + k + 1):
            t = tj2(c[1], k, lp)
            if t > 0:
                pairs.append((c, lp, q[c] * (2 * lp + 1) * t))
    dV = np.zeros_like(W)
    for it in range(maxit):
        Wt = W + dV
        D = np.zeros_like(W)
        E2 = np.zeros(W.shape[1])
        for c, lp, coef in pairs:
            e, V = basis[lp]
            nocc = sum(1 for t in core if t[1] == lp)
            a = V.T @ (-(B * ph[c])[:, None] * Wt)
            a[:nocc] = 0.0  # на занятое место не перейти
            a[nocc:] /= (e[nocc:] - E[c])[:, None]
            dphi = V @ a
            bp = (B * ph[c])[:, None] * dphi
            E2 += coef / (2 * k + 1) * h * (W * bp).sum(0)
            D += coef * bp
        if not coupled:
            return E2, 0
        newdV = 2 / (2 * k + 1) * h * (GK[k] @ D)
        ch = np.max(np.abs(newdV - dV)) / max(np.max(np.abs(newdV)), 1e-30)
        dV = newdV if it == 0 else 0.5 * newdV + 0.5 * dV
        if it > 0 and ch < tol:
            return E2, it
    return E2, -1


def vpol(core, q, ph, E, basis, coupled):
    VP = np.zeros(NR)
    alph, its = {}, []
    for k in KS:
        E2, it = response(core, q, ph, E, basis, k, coupled)
        VP += E2[:NR]
        alph[k] = -2 * E2[NR]
        its.append(it)
    out = np.zeros(N)
    lr = np.log(rr)
    ins, far = rr < RG[0], rr > RG[-1]
    mid = ~ins & ~far
    out[mid] = -np.exp(np.interp(lr[mid], np.log(RG), np.log(-VP)))
    out[ins] = VP[0] * (rr[ins] / RG[0]) ** 2
    out[far] = -sum(alph[k] / (2 * rr[far] ** (2 * k + 2)) for k in KS)
    asym40 = -sum(alph[k] / (2 * RG[-1] ** (2 * k + 2)) for k in KS)
    return out, alph, its, VP[-1], asym40


if MODE_P in ('check', 'all'):
    print(f'сетка N = {N}; мест R: {NR} от {RG[0]} до {RG[-1]}')
    e1, p1 = local_state(-1 / rr, 1, 0, -0.5005)
    basis = {lp: channel_basis(ham(lp, -1 / rr)) for lp in (1, 2, 3)}
    out = []
    for k, ref in zip(KS, (4.5, 15.0, 131.25)):
        E2, _ = response([(1, 0)], {(1, 0): 1}, {(1, 0): p1}, {(1, 0): e1}, basis, k, False)
        a = -2 * E2[NR]
        out.append(f'α{k} = {a:.4f} ({ref}, {abs(a / ref - 1):.1e})')
    print('проверка водорода (П-Н): ' + ', '.join(out), flush=True)

if MODE_P in ('run', 'all'):
    print('\n=== Внешний электрон: К2 (Р-201), П-Н и П-С (с подстройкой внутренней части), везде с поправкой К2')
    keys = ('К2', 'П-Н', 'П-С')
    rat = {kk: [] for kk in keys}
    match = {kk: 0 for kk in keys}
    share = {}
    ncase = 0
    for sys_, (Z, cname, lev, lim) in data.items():
        if ONLY_P and sys_ not in ONLY_P:
            continue
        t0 = time.time()
        core = cores[cname]
        q, u, Eh, ph_h, ith, ch = scf_hartree(Z, core)
        q, Ef, ph_f, itf, cf = scf_hf(Z, core, Eh, ph_h)
        lps = sorted(set(lp for c in core for k in KS for lp in range(abs(c[1] - k), c[1] + k + 1) if tj2(c[1], k, lp) > 0))
        basis = {lp: channel_basis(fock(Z, lp, core, ph_f, q)) for lp in lps}
        ov = min(abs(np.sqrt(h) * (basis[t[1]][1][:, i] @ (B * ph_f[t]))) for l in set(t[1] for t in core)
                 for i, t in enumerate(sorted([t for t in core if t[1] == l])))
        vp = {'К2': np.zeros(N)}
        info = {}
        for kk, cp in (('П-Н', False), ('П-С', True)):
            vp[kk], alph, its, v40, a40 = vpol(core, q, ph_f, Ef, basis, cp)
            info[kk] = (alph, its, v40, a40)
        res = {kk: {} for kk in keys}
        for k, l in outer[cname]:
            F = fock(Z, l, core, ph_f, q)
            Vd = -Z / rr + sum(q[t] * u_of_phi(ph_f[t]) for t in core)
            for kk in keys:
                Fk = F.copy()
                Fk[IDX, IDX] += B * vp[kk]
                e, ph = dense_state(Fk, k, l, wkb_guess(Vd + vp[kk], k, l) * 1.02)
                mv, dar, so = corrections(Z, ph, l, core, q, ph_f)
                res[kk][f'{k}{letters[l]}'] = (e + mv + dar + so) * HC
        low_d = min(lev, key=lambda s: lev[s])
        print(f'\n  {sys_}: итераций ядра {itf}{"" if cf else " НЕ СОШЛОСЬ"}; занятые петли = низшие в своих каналах (наименьшее совпадение {ov:.6f}); '
              f'данные: нижнее {low_d}, предел {lim:.0f}; {time.time() - t0:.0f} с')
        for kk in ('П-Н', 'П-С'):
            alph, its, v40, a40 = info[kk]
            print(f'    {kk}: α₁ {alph[1]:.3f}, α₂ {alph[2]:.3f}, α₃ {alph[3]:.3f} ат. ед.; итераций по k {its}; V(40) {v40:.3e} против хвоста {a40:.3e}')
        for kk in keys:
            Eo = res[kk]
            low = min(Eo, key=lambda s: Eo[s])
            rel = ', '.join(f'{s} {Eo[s] - Eo[low]:8.0f} ({lev[s] - lev[low_d]:8.0f})' for s in lev)
            dd = []
            for s in lev:
                k = int(s[0])
                dm = depth(Eo[s], k, qch[sys_])
                ddat = depth(-lim + lev[s], k, qch[sys_])
                dd.append(f'{s} {ddat / dm:.3f}' if abs(dm) > 1000 else f'{s} {ddat - dm:+.0f}см')
                if s[1] == 's':
                    rat[kk].append((sys_, ddat / dm - 1))
                    if kk == 'П-С':
                        share[sys_] = (res['К2'][s] - Eo[s]) / abs(ddat)  # исправлено после пробного счёта Na: знак доли
            print(f'    {kk:4s}: нижнее {low}; ионизация {-Eo[low]:8.0f} ({lim:8.0f}); над нижним: {rel}')
            print(f'          глубина данные / модель: ' + ', '.join(dd))
            if sys_ != 'Na':
                match[kk] += (low == low_d)
        if sys_ != 'Na':
            ncase += 1
        sys.stdout.flush()
    print()
    for kk in keys:
        v = np.array([x for _, x in rat[kk]])
        print(f'  мерка 1 — {kk}: среднее (отношение глубины s − 1) {v.mean():+.3f}; наименьшее отношение {1 + v.min():.3f} ({rat[kk][int(v.argmin())][0]})')
    v = np.array([x for _, x in rat['П-С']])
    verdict = ('подстройка закрывает остаток' if abs(v.mean()) < 0.034 and v.min() >= -0.03 else
               ('закрывает с перелётом' if abs(v.mean()) < 0.034 else 'мало'))
    print(f'  мерка 1 (П-С): {verdict}')
    groups = {'нейтральные': ('Na', 'K', 'Rb', 'Cs'), '+1': ('Ca+', 'Sr+', 'Ba+'), '+2': ('Sc2+', 'Y2+', 'La2+'), '+3': ('Ti3+', 'Zr3+', 'Ce3+')}
    gm = {g: np.mean([share[s] for s in ss if s in share]) for g, ss in groups.items() if any(s in share for s in ss)}
    print('  мерка 2 — добавка П-С в долях глубины s по заряду: ' + ', '.join(f'{g} {x:.3f}' for g, x in gm.items()) +
          f' — падает по заряду: {"да" if all(a > b for a, b in zip(list(gm.values()), list(gm.values())[1:])) else "нет"}')
    print(f'  мерка 3 — нижнее место против данных (из {ncase}): ' + ', '.join(f'{kk} {match[kk]}' for kk in keys))
