# Подстройка внутренней части с задержкой (В-523): совместный сдвиг пары «внешний + внутренний»,
# второй порядок по связи 1/r₁₂ с двумя расстройками частоты. Правила: atom_delay_rules_2026-12-09.md.
# Ядро, сетка, внешний электрон и поправка К2 — как в atom_exchange.py, atom_relat.py, atom_polar.py (Р-200, Р-201, Р-202).
#
# E⁽²⁾ = E1 + E2 (спин-орбитали; a, b — внутренние, r, s — все не внутренние места, v — внешний):
#   E1 = ½ Σ_{a,r,s} |⟨rs||va⟩|² / (ε_v + ε_a − ε_r − ε_s)        — совместный сдвиг (п. 3) с переставленным членом (п. 7а)
#   E2 = −½ Σ_{a,b,s} |⟨vs||ab⟩|² / (ε_a + ε_b − ε_v − ε_s)       — занятое место (п. 7б)
# Вариант «Т» (точка, В-521): в E1 расстройка внешнего ε_r − ε_v отброшена.
import sys, os, time
from math import factorial as fct_, pi, sqrt
from functools import lru_cache
import numpy as np

N_ARG = sys.argv[1] if len(sys.argv) > 1 else '2500'
MODE_D = sys.argv[2] if len(sys.argv) > 2 else 'all'
ONLY_D = sys.argv[3].split(',') if len(sys.argv) > 3 and sys.argv[3] != '-' else None
ECUT = float(sys.argv[4]) if len(sys.argv) > 4 else 2000.0   # верх набора мест, ат. ед.
LMAX = int(sys.argv[5]) if len(sys.argv) > 5 else 7           # наибольшее ℓ промежуточных мест
here = os.path.dirname(os.path.abspath(__file__))
sys.argv = ['atom_polar.py', N_ARG, 'none']
exec(open(os.path.join(here, 'atom_polar.py'), encoding='utf-8').read())


# ---------- угловая часть ----------
@lru_cache(maxsize=None)
def w3j(j1, j2, j3, m1, m2, m3):
    if m1 + m2 + m3 != 0 or j3 > j1 + j2 or j3 < abs(j1 - j2) or abs(m1) > j1 or abs(m2) > j2 or abs(m3) > j3:
        return 0.0
    tri = fct_(j1 + j2 - j3) * fct_(j1 - j2 + j3) * fct_(-j1 + j2 + j3) / fct_(j1 + j2 + j3 + 1)
    pre = sqrt(tri * fct_(j1 + m1) * fct_(j1 - m1) * fct_(j2 + m2) * fct_(j2 - m2) * fct_(j3 + m3) * fct_(j3 - m3))
    s = 0.0
    for t in range(max(0, j2 - j3 - m1, j1 - j3 + m2), min(j1 + j2 - j3, j1 - m1, j2 + m2) + 1):
        s += (-1) ** t / (fct_(t) * fct_(j3 - j2 + t + m1) * fct_(j3 - j1 + t - m2) * fct_(j1 + j2 - j3 - t) *
                          fct_(j1 - t - m1) * fct_(j2 - t + m2))
    return (-1) ** (j1 - j2 - m3) * pre * s


@lru_cache(maxsize=None)
def gnt(l1, m1, l2, m2, l3, m3):
    """∫ Y_{l1 m1} Y_{l2 m2} Y_{l3 m3} dΩ"""
    return sqrt((2 * l1 + 1) * (2 * l2 + 1) * (2 * l3 + 1) / (4 * pi)) * w3j(l1, l2, l3, 0, 0, 0) * w3j(l1, l2, l3, m1, m2, m3)


def ang(k, l1, m1, l2, m2, l3, m3, l4, m4):
    """угловая часть ⟨(l1 m1)(l2 m2)| мультиполь k |(l3 m3)(l4 m4)⟩: электрон 1 из l3 в l1, электрон 2 из l4 в l2"""
    q = m3 - m1
    if abs(q) > k or m2 != q + m4:
        return 0.0
    a1 = (-1) ** (m1 + q) * gnt(l1, -m1, k, -q, l3, m3)
    if a1 == 0.0:
        return 0.0
    return 4 * pi / (2 * k + 1) * a1 * (-1) ** m2 * gnt(l2, -m2, k, q, l4, m4)


def ks(l1, l2, l3, l4):
    """k, разрешённые и для пары (l1, l2), и для пары (l3, l4)"""
    return [k for k in range(0, l1 + l2 + 1) if (l1 + l2 + k) % 2 == 0 and k >= abs(l1 - l2)
            and (l3 + l4 + k) % 2 == 0 and abs(l3 - l4) <= k <= l3 + l4]


@lru_cache(maxsize=None)
def coef1(lv, la, lr, ls):
    """E1: прямой Σ_m ⟨va|rs⟩⟨rs|va⟩ и переставленный Σ_m ⟨va|rs⟩⟨rs|av⟩, средние по m_v, со спином"""
    kd, ke = ks(lv, lr, la, ls), ks(la, lr, lv, ls)
    D = np.zeros((len(kd), len(kd)))
    X = np.zeros((len(kd), len(ke)))
    for mv in range(-lv, lv + 1):
        for ma in range(-la, la + 1):
            for mr in range(-lr, lr + 1):
                ms = mv + ma - mr
                if abs(ms) > ls:
                    continue
                d = np.array([ang(k, lr, mr, ls, ms, lv, mv, la, ma) for k in kd])
                x = np.array([ang(k, lr, mr, ls, ms, la, ma, lv, mv) for k in ke])
                D += np.outer(d, d)
                X += np.outer(d, x)
    return kd, ke, 2 * D / (2 * lv + 1), X / (2 * lv + 1)


@lru_cache(maxsize=None)
def coef2(lv, la, lb, ls):
    """E2: прямой Σ_m ⟨ab|vs⟩⟨vs|ab⟩ и переставленный Σ_m ⟨ab|vs⟩⟨vs|ba⟩"""
    kd, ke = ks(lv, la, ls, lb), ks(lv, lb, ls, la)
    D = np.zeros((len(kd), len(kd)))
    X = np.zeros((len(kd), len(ke)))
    for mv in range(-lv, lv + 1):
        for ma in range(-la, la + 1):
            for mb in range(-lb, lb + 1):
                ms = ma - mv + mb
                if abs(ms) > ls:
                    continue
                d = np.array([ang(k, lv, mv, ls, ms, la, ma, lb, mb) for k in kd])
                x = np.array([ang(k, lv, mv, ls, ms, lb, mb, la, ma) for k in ke])
                D += np.outer(d, d)
                X += np.outer(d, x)
    return kd, ke, 2 * D / (2 * lv + 1), X / (2 * lv + 1)


GKALL = {}


def gk(k):
    if k not in GKALL:
        GKALL[k] = np.exp(-k * ABSD - XMAX)
    return GKALL[k]


# ---------- система ----------
def prepare(Z, core):
    q, u, Eh, ph_h, ith, ch = scf_hartree(Z, core)
    q, Ef, ph_f, itf, cf = scf_hf(Z, core, Eh, ph_h)
    bas = {}
    for l in range(0, LMAX + 1):
        e, V = channel_basis(fock(Z, l, core, ph_f, q))
        nocc = sum(1 for t in core if t[1] == l)
        bas[l] = (e, V, nocc)
    ov = min(abs(np.sqrt(h) * (bas[t[1]][1][:, i] @ (B * ph_f[t]))) for l in set(t[1] for t in core)
             for i, t in enumerate(sorted([t for t in core if t[1] == l])))
    return q, Ef, ph_f, itf, cf, bas, ov


def virt(bas, l, with_core=False):
    e, V, nocc = bas[l]
    keep = np.arange(len(e)) >= (0 if with_core else nocc)
    keep &= e < ECUT
    return e[keep], V[:, keep]


def second_order(core, Ef, ph_f, bas, nv, lv, kmax=None, with_core_r=False, only_dir=False, kmin=0):
    """E1 (прямой, переставленный; с расстройкой внешнего и без), E2; по ℓ промежуточных мест"""
    ev_all, Vv_all, _ = bas[lv]
    ev = ev_all[nv - lv - 1]
    phv = Vv_all[:, nv - lv - 1] / np.sqrt(h)
    out = dict(d=0.0, x=0.0, d0=0.0, x0=0.0, d3=0.0, e2=0.0, dmax=-1e9, byl=np.zeros(LMAX + 1))
    vr = {l: virt(bas, l, with_core_r) for l in range(LMAX + 1)}
    vs = {l: virt(bas, l) for l in range(LMAX + 1)}
    Xv = {l: (vs[l][1] * (B * phv)[:, None]).T for l in range(LMAX + 1)}          # для s (и r без внутренних)
    Xvr = {l: (vr[l][1] * (B * phv)[:, None]).T for l in range(LMAX + 1)}
    for a in core:
        la, ea = a[1], Ef[a]
        Bpa = B * ph_f[a]
        Ps, Pr = {}, {}   # G_k · (B φ_a φ_s) и G_k · (B φ_a φ_r) для всех мест канала
        for l in range(LMAX + 1):
            for k in range(abs(l - la), l + la + 1, 2):
                if (kmax is not None and k > kmax) or k < kmin:
                    continue
                Ps[(l, k)] = gk(k) @ (vs[l][1] * Bpa[:, None])
                Pr[(l, k)] = Ps[(l, k)] if not with_core_r else gk(k) @ (vr[l][1] * Bpa[:, None])
        for lr in range(LMAX + 1):
            er = vr[lr][0]
            for ls in range(LMAX + 1):
                kd, ke, Cd, Cx = coef1(lv, la, lr, ls)
                kd2 = [k for k in kd if k >= kmin and (kmax is None or k <= kmax)]
                ke2 = [k for k in ke if k >= kmin and (kmax is None or k <= kmax)]
                if not kd2:
                    continue
                es = vs[ls][0]
                Dn = ev + ea - er[:, None] - es[None, :]
                D0 = (ea - es)[None, :]
                Rd = {k: h * (Xvr[lr] @ Ps[(ls, k)]) for k in kd2}   # R^k(rs; va)
                numd = np.zeros((len(er), len(es)))
                num3 = np.zeros((len(er), len(es)))
                for i, k in enumerate(kd):
                    if k not in Rd:
                        continue
                    for j, k2 in enumerate(kd):
                        if k2 in Rd and abs(Cd[i, j]) > 1e-12:
                            t = Cd[i, j] * Rd[k] * Rd[k2]
                            numd += t
                            if k <= 3 and k2 <= 3:
                                num3 += t
                sd = float(np.sum(numd / Dn))
                out['d'] += sd
                out['d0'] += float(np.sum(numd / D0))
                out['d3'] += float(np.sum(num3 / Dn))
                out['byl'][max(lr, ls)] += sd
                if np.any(numd != 0):
                    out['dmax'] = max(out['dmax'], float(np.max(Dn[np.abs(numd) > 1e-14 * np.abs(numd).max()])))
                if only_dir or not ke2:
                    continue
                Re = {k: h * (Pr[(lr, k)].T @ Xv[ls].T) for k in ke2}   # R^k(rs; av)
                numx = np.zeros((len(er), len(es)))
                for i, k in enumerate(kd):
                    if k not in Rd:
                        continue
                    for j, k2 in enumerate(ke):
                        if k2 in Re and abs(Cx[i, j]) > 1e-12:
                            numx += Cx[i, j] * Rd[k] * Re[k2]
                sx = -float(np.sum(numx / Dn))
                out['x'] += sx
                out['x0'] += -float(np.sum(numx / D0))
                out['byl'][max(lr, ls)] += sx
    if only_dir:
        return ev, phv, out
    # E2: занятое место
    for a in core:
        for b in core:
            la, lb = a[1], b[1]
            for ls in range(LMAX + 1):
                kd, ke, Cd, Cx = coef2(lv, la, lb, ls)
                if not kd:
                    continue
                es, Vs = vs[ls]
                D2 = Ef[a] + Ef[b] - ev - es
                Rd = {k: h ** 1.5 * ((gk(k) @ (B * phv * ph_f[a])) @ (Vs * (B * ph_f[b])[:, None])) for k in kd}
                Re = {k: h ** 1.5 * ((gk(k) @ (B * phv * ph_f[b])) @ (Vs * (B * ph_f[a])[:, None])) for k in ke}
                num = np.zeros(len(es))
                for i, k in enumerate(kd):
                    for j, k2 in enumerate(kd):
                        if abs(Cd[i, j]) > 1e-12:
                            num += Cd[i, j] * Rd[k] * Rd[k2]
                    for j, k2 in enumerate(ke):
                        if abs(Cx[i, j]) > 1e-12:
                            num -= Cx[i, j] * Rd[k] * Re[k2]
                out['e2'] += -float(np.sum(num / D2))
    return ev, phv, out


# ---------- проверки метода ----------
if MODE_D in ('check', 'all'):
    print(f'сетка N = {N}; верх набора мест {ECUT:g} ат. ед.; ℓ промежуточных мест до {LMAX}')
    # (1) угловые множители против готовой формулы прямого члена
    worst = 0.0
    offd = 0.0
    for lv in range(4):
        for la in range(3):
            for lr in range(LMAX + 1):
                for ls in range(LMAX + 1):
                    kd, ke, Cd, Cx = coef1(lv, la, lr, ls)
                    for i, k in enumerate(kd):
                        ref = 2 * (2 * lr + 1) * (2 * ls + 1) * (2 * la + 1) / (2 * k + 1) * tj2(lr, k, lv) * tj2(ls, k, la)
                        worst = max(worst, abs(Cd[i, i] - ref))
                        for j in range(len(kd)):
                            if j != i:
                                offd = max(offd, abs(Cd[i, j]))
    from sympy.physics.wigner import gaunt as sgaunt
    gerr = max(abs(gnt(l1, m1, l2, m2, l3, -m1 - m2) - float(sgaunt(l1, l2, l3, m1, m2, -m1 - m2)))
               for l1 in range(4) for l2 in range(5) for l3 in range(6) for m1 in range(-l1, l1 + 1) for m2 in range(-l2, l2 + 1)
               if abs(m1 + m2) <= l3)
    print(f'угловые множители: прямой против готовой формулы {worst:.1e}; перекрёстные k ≠ k′ {offd:.1e}; Гаунт против sympy {gerr:.1e}')
    # (2) предел «точка»: прямой член, k = 1–3, r по всем местам (с внутренними), без расстройки внешнего — должен повторить П-Н Р-202
    for sys_ in ('Na', 'Cs'):
        Z, cname, lev, lim = data[sys_]
        core = cores[cname]
        t0 = time.time()
        q, Ef, ph_f, itf, cf, bas, ov = prepare(Z, core)
        basis = {lp: (bas[lp][0], bas[lp][1]) for lp in range(LMAX + 1)}
        vpn = vpol(core, q, ph_f, Ef, basis, False)[0]
        nv, lv = outer[cname][0]
        ev, phv, o = second_order(core, Ef, ph_f, bas, nv, lv, kmax=3, with_core_r=True, only_dir=True, kmin=1)
        ref = h * np.sum(B * phv ** 2 * vpn)
        nkeep = {l: len(virt(bas, l)[0]) for l in range(LMAX + 1)}
        print(f'  {sys_} {nv}{letters[lv]}: точка через пары (k = 1–3) {o["d0"] * HC:9.1f} см⁻¹, через V(R) Р-202 П-Н {ref * HC:9.1f} см⁻¹, '
              f'расхождение {abs(o["d0"] / ref - 1):.1e}; мест в наборе по ℓ {list(nkeep.values())}; {time.time() - t0:.0f} с', flush=True)

# ---------- счёт ----------
if MODE_D in ('run', 'all'):
    print('\n=== Внешний электрон: К2 (Р-201), Т — точка (без расстройки внешнего), З — с задержкой (В-523); везде с поправкой К2')
    keys = ('К2', 'Т', 'З')
    rat = {kk: [] for kk in keys}
    match = {kk: 0 for kk in keys}
    match_nf = {kk: 0 for kk in keys}
    ncase, ncase_nf = 0, 0
    Qs = {'s, p': [], 'd, f': []}
    Qlow = []
    xs, bs, tails = [], [], []
    flagged = []
    for sys_, (Z, cname, lev, lim) in data.items():
        if ONLY_D and sys_ not in ONLY_D:
            continue
        t0 = time.time()
        core = cores[cname]
        q, Ef, ph_f, itf, cf, bas, ov = prepare(Z, core)
        res = {kk: {} for kk in keys}
        lines, flag_sys = [], []
        for nv, lv in outer[cname]:
            ev, phv, o = second_order(core, Ef, ph_f, bas, nv, lv)
            name = f'{nv}{letters[lv]}'
            phn = normalize(phv)
            okn = nodes(phn) == nv - lv - 1
            mv, dar, so = corrections(Z, phn, lv, core, q, ph_f)
            k2 = ev + mv + dar + so
            eT = o['d0'] + o['x0'] + o['e2']
            eZ = o['d'] + o['x'] + o['e2']
            res['К2'][name] = k2 * HC
            res['Т'][name] = (k2 + eT) * HC
            res['З'][name] = (k2 + eZ) * HC
            Q = o['d'] / o['d0']
            Qs['s, p' if lv <= 1 else 'd, f'].append(Q)
            xs.append(o['x'] / o['d'])
            bs.append(o['e2'] / (o['d'] + o['x']))
            tail = o['byl'][LMAX] / (o['d'] + o['x'])
            tails.append(tail)
            fl = o['dmax'] > -0.02
            if fl:
                flag_sys.append(name)
                flagged.append(f'{sys_} {name}')
            lines.append(f'    {name}: прямой З {o["d"] * HC:9.0f} (Т {o["d0"] * HC:9.0f}; k ≤ 3: {o["d3"] * HC:9.0f}), переставленный З {o["x"] * HC:8.0f} '
                         f'(Т {o["x0"] * HC:8.0f}), занятое место {o["e2"] * HC:+7.0f} см⁻¹; З/Т прямого {Q:.3f}; '
                         f'доля ℓ = {LMAX} {tail:.3f}; наибольший знаменатель {o["dmax"]:+.3f}{" РЕЗОНАНС" if fl else ""}'
                         f'{"" if okn else " УЗЛЫ НЕ ТЕ"}')
        low_d = min(lev, key=lambda s: lev[s])
        Qlow.append((sys_, [l for l in lines if l.startswith(f'    {low_d}:')]))
        print(f'\n  {sys_}: итераций ядра {itf}{"" if cf else " НЕ СОШЛОСЬ"}; занятые петли = низшие в своих каналах (наименьшее совпадение {ov:.6f}); '
              f'данные: нижнее {low_d}, предел {lim:.0f}; {time.time() - t0:.0f} с')
        for l in lines:
            print(l)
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
            print(f'    {kk:3s}: нижнее {low}; ионизация {-Eo[low]:8.0f} ({lim:8.0f}); над нижним: {rel}')
            print(f'          глубина данные / модель: ' + ', '.join(dd))
            if sys_ != 'Na':
                match[kk] += (low == low_d)
                if not flag_sys:
                    match_nf[kk] += (low == low_d)
        if sys_ != 'Na':
            ncase += 1
            ncase_nf += not flag_sys
        sys.stdout.flush()
    print()
    for kk in keys:
        v = np.array([x for _, x in rat[kk]])
        print(f'  мерка 1 — {kk}: среднее (отношение глубины s − 1) {v.mean():+.3f}; наименьшее {1 + v.min():.3f} ({rat[kk][int(v.argmin())][0]}), '
              f'наибольшее {1 + v.max():.3f} ({rat[kk][int(v.argmax())][0]})')
    v = np.array([x for _, x in rat['З']])
    if v.mean() >= 0.034:
        verdict = 'мало'
    elif v.mean() <= -0.034:
        verdict = 'много'
    elif v.min() >= -0.034 and v.max() <= 0.034:
        verdict = 'задержка закрывает остаток'
    else:
        verdict = 'в среднем закрывает, по отдельности нет'
    print(f'  мерка 1 (З): {verdict}')
    msp, mdf = np.mean(Qs['s, p']), np.mean(Qs['d, f'])
    print(f'  мерка 2 — З/Т прямого члена: s, p среднее {msp:.3f} ({min(Qs["s, p"]):.3f}–{max(Qs["s, p"]):.3f}); '
          f'd, f среднее {mdf:.3f} ({min(Qs["d, f"]):.3f}–{max(Qs["d, f"]):.3f}) — у d, f задержка сильнее: {"да" if mdf < msp else "нет"}')
    print(f'  мерка 3 — нижнее место против данных (из {ncase}): ' + ', '.join(f'{kk} {match[kk]}' for kk in keys) +
          f'; без систем с резонансом (из {ncase_nf}): ' + ', '.join(f'{kk} {match_nf[kk]}' for kk in keys))
    print(f'  сведения: переставленный / прямой (З) {np.mean(xs):+.3f} ({min(xs):+.3f}…{max(xs):+.3f}); '
          f'занятое место / (прямой + переставленный) {np.mean(bs):+.3f} ({min(bs):+.3f}…{max(bs):+.3f}); '
          f'доля ℓ = {LMAX} {np.mean(tails):.3f} (до {max(tails):.3f}); резонансы: {", ".join(flagged) if flagged else "нет"}')
