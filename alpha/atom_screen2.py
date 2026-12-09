# Заслонение, шаг (б) В-525: второй порядок Р-203, где отклик внутренней части идёт через цепочку (В-525, Р-204).
# Правила: atom_screen2_rules_2026-12-09.md. Ядро, сетка, места, угловые множители второго порядка — как в atom_delay.py (Р-203);
# ядро цепочки (прямая часть и переставленный член) — как в atom_screen.py (Р-204), для любого ранга k.
#
# Сдвиг внутренней части ранга k на частоте ω (X — вперёд, Y — назад): (A − ω)X + BY = −F, BX + (A + ω)Y = −F,
# A = Δ + K_A, B = K_B (K_A — от X: прямой и переставленный δφ_b·Y[φ_b, φ_a]; K_B — от Y: прямой и переставленный φ_b·Y[δφ_b, φ_a]).
# Собственные колебания внутренней части: Ω_n² — собственные числа Lᵀ S L, S = A + B, A − B = L Lᵀ (в весах пар).
# Второй порядок с колебаниями вместо пар (задержка — точно, по каждому колебанию):
#   место m не внутреннее: Σ_n |A_mn|² / (ε_v − ε_m − Ω_n);  внутреннее c: Σ_n |A_cn|² / (ε_v − ε_c + Ω_n).
# Без цепочки (K = 0): Ω = Δ пары, и это ровно Р-203. Считаем разность «с цепочкой − без» в наборе пар с Δ < EC (места внешнего
# электрона — ниже EC) и прибавляем к Р-203.
import sys, os, time, re
from functools import lru_cache
import numpy as np

N_ARG = sys.argv[1] if len(sys.argv) > 1 else '2500'
MODE_B = sys.argv[2] if len(sys.argv) > 2 else 'all'
ONLY_B = sys.argv[3].split(',') if len(sys.argv) > 3 and sys.argv[3] != '-' else None
EC = float(sys.argv[4]) if len(sys.argv) > 4 else 100.0    # верх разности уровней пары (место − внутреннее) для цепочки, ат. ед.
KC = int(sys.argv[5]) if len(sys.argv) > 5 else 9          # наибольший ранг сдвига с цепочкой
here = os.path.dirname(os.path.abspath(__file__))
sys.argv = ['atom_delay.py', N_ARG, 'none', '-', '2000', '7']
exec(open(os.path.join(here, 'atom_delay.py'), encoding='utf-8').read())
ECUT0 = ECUT


# ---------- угловая часть цепочки ранга k ----------
def cme(lp, l, m, k):
    """⟨ℓ′ m|C^k_0|ℓ m⟩"""
    return np.sqrt(4 * np.pi / (2 * k + 1)) * (-1) ** m * gnt(lp, -m, k, 0, l, m)


def chans(l, k):
    return [lp for lp in range(abs(l - k), min(l + k, LMAX) + 1) if (l + k + lp) % 2 == 0 and tj2(l, k, lp) > 0]


def wgt(k, la, lp):
    return 2 * (2 * la + 1) * (2 * lp + 1) * tj2(la, k, lp) / (2 * k + 1)


@lru_cache(maxsize=None)
def coefs(k, la, lp, lb, lpp):
    """множители ядра для петли (a, ℓ′) от сдвига петли (b, ℓ″): DA, DB — прямой от X и от Y; X1[K′] — переставленный от X,
    X2[K′] — от Y; разброс по m_a и наибольший прямой при K ≠ k — для проверки"""
    out = []
    for ma in range(-la, la + 1):
        ca = cme(lp, la, ma, k)
        if abs(ca) < 1e-12:
            continue
        DA, DB, X1, X2 = {}, {}, {}, {}
        for K in range(0, 11):
            da = db = x1 = x2 = 0.0
            for mb in range(-lb, lb + 1):
                cb = cme(lpp, lb, mb, k)
                if cb == 0.0:
                    continue
                da += 2 * cb * ang(K, lp, ma, lb, mb, la, ma, lpp, mb)
                db += 2 * cb * ang(K, lp, ma, lpp, mb, la, ma, lb, mb)
                x1 += cb * ang(K, lp, ma, lb, mb, lpp, mb, la, ma)
                x2 += cb * ang(K, lp, ma, lpp, mb, lb, mb, la, ma)
            for dct, v in ((DA, da), (DB, db), (X1, x1), (X2, x2)):
                if abs(v) > 1e-13:
                    dct[K] = v / ca
        out.append((DA, DB, X1, X2))
    spread = 0.0
    for o in out[1:]:
        for i in range(4):
            for K in set(o[i]) | set(out[0][i]):
                spread = max(spread, abs(o[i].get(K, 0.0) - out[0][i].get(K, 0.0)))
    DA, DB, X1, X2 = out[0]
    stray = max([abs(v) for K, v in list(DA.items()) + list(DB.items()) if K != k] + [0.0])
    return DA.get(k, 0.0), DB.get(k, 0.0), X1, X2, spread, stray


# ---------- цепочка: колебания внутренней части ранга k ----------
def pmask(bas, l, ea, ec, cut):
    """места пары (a → место ℓ): не внутренние и ниже верха; верх — по разнице уровней пары (Δ) или по высоте места (место)"""
    e, V, nocc = bas[l]
    return (np.arange(len(e)) >= nocc) & ((e - ea < ec) if cut == 'Δ' else (e < ec))


def chain(core, Ef, ph_f, bas, k, ec, cut='Δ'):
    pairs = [(a, lp) for a in core for lp in chans(a[1], k)]
    Vc = {}
    for a, lp in pairs:
        keep = pmask(bas, lp, Ef[a], ec, cut)
        Vc[(a, lp)] = (bas[lp][0][keep], bas[lp][1][:, keep])
    pairs = [pq for pq in pairs if Vc[pq][1].shape[1] > 0]      # пары без мест ниже верха (глубокие петли) — не берём
    sizes = [Vc[pq][1].shape[1] for pq in pairs]
    off = np.concatenate([[0], np.cumsum(sizes)]).astype(int)
    P = int(off[-1])
    dlt = np.concatenate([Vc[(a, lp)][0] - Ef[a] for a, lp in pairs])
    wv = np.concatenate([np.full(n, wgt(k, a[1], lp)) for (a, lp), n in zip(pairs, sizes)])
    KA = np.zeros((P, P))
    KB = np.zeros((P, P))
    spread = stray = 0.0
    CGd = {(b, lpp): h * (gk(k) @ (Vc[(b, lpp)][1] * (B * ph_f[b])[:, None])) for b, lpp in pairs}
    Yab = {}
    for i, (a, lp) in enumerate(pairs):
        La = (Vc[(a, lp)][1] * (B * ph_f[a])[:, None]).T
        cache = {}
        for j, (b, lpp) in enumerate(pairs):
            DA, DB, X1, X2, sp, st = coefs(k, a[1], lp, b[1], lpp)
            spread, stray = max(spread, sp), max(stray, st)
            blk = La @ CGd[(b, lpp)]
            bA, bB = DA * blk, DB * blk
            for K, x in X1.items():
                if (a, b, K) not in Yab:
                    Yab[(a, b, K)] = h * (gk(K) @ (B * ph_f[b] * ph_f[a]))
                bA -= x * (Vc[(a, lp)][1].T @ (Vc[(b, lpp)][1] * (B * Yab[(a, b, K)])[:, None]))
            for K, x in X2.items():
                if (b, lpp, K) not in cache:
                    cache[(b, lpp, K)] = h * (gk(K) @ (Vc[(b, lpp)][1] * (B * ph_f[a])[:, None]))
                bB -= x * ((Vc[(a, lp)][1] * (B * ph_f[b])[:, None]).T @ cache[(b, lpp, K)])
            KA[off[i]:off[i + 1], off[j]:off[j + 1]] = bA
            KB[off[i]:off[i + 1], off[j]:off[j + 1]] = bB
    sw = np.sqrt(wv)
    S = (np.diag(dlt) + KA + KB) * sw[:, None] / sw[None, :]
    D = (np.diag(dlt) + KA - KB) * sw[:, None] / sw[None, :]
    asym = max(np.linalg.norm(S - S.T) / np.linalg.norm(S), np.linalg.norm(D - D.T) / np.linalg.norm(D))
    S, D = (S + S.T) / 2, (D + D.T) / 2
    del KA, KB
    L = np.linalg.cholesky(D)
    om2, U = np.linalg.eigh(L.T @ S @ L)
    R = L @ U
    return dict(pairs=pairs, Vc=Vc, off=off, dlt=dlt, wv=wv, Om=np.sqrt(np.maximum(om2, 0)), om2min=float(om2.min()), R=R, P=P,
                asym=asym, spread=spread, stray=stray, S=S)


def static_alpha(ch, ph_f):
    """α₁ (k = 1) и правило сумм TRK (S(1) = 2h Fᵀ(A − B)F) — с цепочкой и без"""
    F = np.concatenate([np.sqrt(w) * (ch['Vc'][(a, lp)][1].T @ (B * rr * ph_f[a])) for (a, lp), w in
                        zip(ch['pairs'], [ch['wv'][o] for o in ch['off'][:-1]])])
    f = ch['R'].T @ F
    aR = 2 * h * np.sum(f ** 2 / ch['Om'] ** 2)
    aU = 2 * h * np.sum(F ** 2 / ch['dlt'])
    tR = 2 * h * np.sum(f ** 2)
    tU = 2 * h * np.sum(F ** 2 * ch['dlt'])
    return aU, aR, tU, tR


# ---------- внешний электрон ----------
def valence(core, Ef, ph_f, bas, nv, lv, chs, ec, cut='Δ'):
    """разности «с цепочкой − без» по рангам k: прямой (d), переставленный (x), занятые места (b); и без цепочки (для проверки)"""
    ev_all, Vv_all, _ = bas[lv]
    ev = ev_all[nv - lv - 1]
    phv = Vv_all[:, nv - lv - 1] / np.sqrt(h)
    Bv = B * phv
    out = {k: dict(dR=0.0, xR=0.0, bR=0.0, dU=0.0, xU=0.0, bU=0.0) for k in chs}
    fmax, cdiff = -1e9, 0.0
    for lm in range(LMAX + 1):
        kh = [k for k in chs if tj2(lm, k, lv) > 0]
        if not kh:
            continue
        e, V, nocc = bas[lm]
        keep = (np.arange(len(e)) >= nocc) & (e < ec)
        em, Vm = e[keep], V[:, keep]
        holes = [c for c in core if c[1] == lm]
        om_p = ev - em
        # концы переставленного члена (частицы): Gend[(a, ℓs, k2)] = V_sᵀ(B φ_v · h G_k2 (B φ_a φ_m))
        need = set()
        for k in kh:
            for (a, ls) in chs[k]['pairs']:
                kd, ke, Cd, Cx = coef1(lv, a[1], lm, ls)
                for k2 in ke:
                    need.add((a, ls, k2))
        Gend = {}
        for a in core:
            for k2 in sorted(set(t[2] for t in need if t[0] == a)):
                CGa = h * (gk(k2) @ (Vm * (B * ph_f[a])[:, None])) / np.sqrt(h)
                for (a_, ls, k2_) in need:
                    if a_ == a and k2_ == k2:
                        Vs = bas[ls][1][:, pmask(bas, ls, Ef[a], ec, cut)]
                        Gend[(a, ls, k2)] = Vs.T @ (CGa * Bv[:, None])
                del CGa
        for k in kh:
            ch = chs[k]
            al = (2 * lm + 1) * tj2(lm, k, lv)
            Um = h * (gk(k) @ (Vm * Bv[:, None])) / np.sqrt(h)
            Uh = [h * (gk(k) @ (Bv * ph_f[c])) for c in holes]
            F = np.zeros((ch['P'], len(em)))
            E = np.zeros((ch['P'], len(em)))
            Fh = np.zeros((ch['P'], len(holes)))
            Eh = np.zeros((ch['P'], len(holes)))
            for i, (a, ls) in enumerate(ch['pairs']):
                sl = slice(ch['off'][i], ch['off'][i + 1])
                Vs = ch['Vc'][(a, ls)][1]
                w = ch['wv'][ch['off'][i]]
                F[sl] = np.sqrt(w) * (Vs.T @ (Um * (B * ph_f[a])[:, None]))
                kd, ke, Cd, Cx = coef1(lv, a[1], lm, ls)
                ii = kd.index(k)
                cdiff = max(cdiff, abs(Cd[ii, ii] - al * w) / (al * w))
                for j, k2 in enumerate(ke):
                    if abs(Cx[ii, j]) > 1e-12:
                        E[sl] += Cx[ii, j] / np.sqrt(w) * Gend[(a, ls, k2)]
                for ci, c in enumerate(holes):
                    Fh[sl, ci] = np.sqrt(w) * (Vs.T @ (B * Uh[ci] * ph_f[a]))
                    kd2, ke2, Cd2, Cx2 = coef2(lv, c[1], a[1], ls)
                    i2 = kd2.index(k)
                    cdiff = max(cdiff, abs(Cd2[i2, i2] - al * w) / (al * w))
                    for j, k2 in enumerate(ke2):
                        if abs(Cx2[i2, j]) > 1e-12:
                            Yvb = h * (gk(k2) @ (Bv * ph_f[a]))
                            Eh[sl, ci] += Cx2[i2, j] / np.sqrt(w) * (Vs.T @ (B * ph_f[c] * Yvb))
            Om, dl = ch['Om'], ch['dlt']
            f, g = ch['R'].T @ F, ch['R'].T @ E
            den = om_p[None, :] - Om[:, None]
            fmax = max(fmax, float(den.max()))
            o = out[k]
            o['dR'] += al * h * float(np.sum(f ** 2 / Om[:, None] / den))
            o['xR'] += -h * float(np.sum(f * g / Om[:, None] / den))
            denU = om_p[None, :] - dl[:, None]
            o['dU'] += al * h * float(np.sum(F ** 2 / denU))
            o['xU'] += -h * float(np.sum(F * E / denU))
            if holes:
                om_h = np.array([ev - Ef[c] for c in holes])
                fh, gh = ch['R'].T @ Fh, ch['R'].T @ Eh
                o['bR'] += h * float(np.sum((al * fh ** 2 - fh * gh) / Om[:, None] / (om_h[None, :] + Om[:, None])))
                o['bU'] += h * float(np.sum((al * Fh ** 2 - Fh * Eh) / (om_h[None, :] + dl[:, None])))
    return ev, phv, out, fmax, cdiff


def build(core, Ef, ph_f, bas, ec, kc, cut='Δ'):
    chs, info = {}, []
    for k in range(0, kc + 1):
        if not any(chans(a[1], k) for a in core):
            continue
        t0 = time.time()
        chs[k] = chain(core, Ef, ph_f, bas, k, ec, cut)
        c = chs[k]
        info.append((k, c['P'], c['asym'], c['spread'], c['stray'], c['om2min'], float(c['Om'].min()), time.time() - t0))
        del c['S']
    return chs, info


def dsum(o, ks_=None):
    ks_ = list(o) if ks_ is None else ks_
    return sum(o[k]['dR'] - o[k]['dU'] + o[k]['xR'] - o[k]['xU'] + o[k]['bR'] - o[k]['bU'] for k in ks_)


# ---------- проверки метода ----------
if MODE_B in ('check', 'all'):
    print(f'сетка N = {N}; ℓ мест до {LMAX}')
    # (1) He, Ne полным набором (верх места {ECUT0}, как в Р-204): α₁ с цепочкой против Р-204 и правило сумм TRK (S(1) = N при цепочке)
    for name, Z, core in (('He', 2, [(1, 0)]), ('Ne', 10, cores['Ne'])):
        t0 = time.time()
        q, Ef, ph_f, itf, cf, bas, ov = prepare(Z, core)
        ch = chain(core, Ef, ph_f, bas, 1, ECUT0, 'место')
        aU, aR, tU, tR = static_alpha(ch, ph_f)
        ne = sum(2 * (2 * t[1] + 1) for t in core)
        print(f'  {name}: α₁ без цепочки {aU:.4f}, с цепочкой {aR:.4f} (Р-204: {"0,9972 и 1,3222" if Z == 2 else "1,9747 и 2,3768"}); '
              f'TRK без цепочки {tU:.4f}, с цепочкой {tR:.4f} (число электронов {ne}); несимметрия {ch["asym"]:.1e}, разброс по m {ch["spread"]:.1e}, '
              f'наименьшее Ω² {ch["om2min"]:.4f}; {time.time() - t0:.0f} с', flush=True)
    # (2) без цепочки — ровно Р-203 в том же наборе (обрезка по высоте места, Na, верх 10);
    # (3) сходимость разности по верху (обрезка по разнице уровней пары Δ: 10, 30, 100) и по k — на местах вне мерок
    tests = {'Na': (11, 'Ne', [(4, 0), (4, 2)]), 'Cs': (55, 'Xe', [(7, 0), (6, 2), (5, 3)])}
    for sys_, (Z, cname, tv) in tests.items():
        t0 = time.time()
        core = cores[cname]
        q, Ef, ph_f, itf, cf, bas, ov = prepare(Z, core)
        print(f'\n  {sys_}: ядро {time.time() - t0:.0f} с', flush=True)
        runs = ([('место', 10.0)] if sys_ == 'Na' else []) + [('Δ', 10.0), ('Δ', 30.0), ('Δ', 100.0)]
        for cut, ec in runs:
            t1 = time.time()
            chs, info = build(core, Ef, ph_f, bas, ec, 9, cut)
            aU, aR, tU, tR = static_alpha(chs[1], ph_f)
            print(f'   обрезка {cut} < {ec:g}: размер по k {[i[1] for i in info]}; несимметрия до {max(i[2] for i in info):.1e}; разброс по m до {max(i[3] for i in info):.1e}; '
                  f'прямой при K ≠ k до {max(i[4] for i in info):.1e}; наименьшее Ω² {min(i[5] for i in info):.4f}; '
                  f'α₁ внутренней части без цепочки {aU:.4f}, с цепочкой {aR:.4f}; {time.time() - t1:.0f} с', flush=True)
            for nv, lv in tv:
                ev, phv, o, fmax, cdiff = valence(core, Ef, ph_f, bas, nv, lv, chs, ec, cut)
                dE = dsum(o)
                byk = [dsum(o, [k]) * HC for k in o]
                nm = f'{nv}{letters[lv]}'
                if cut == 'место':
                    globals()['ECUT'] = ec
                    ev2, phv2, o2 = second_order(core, Ef, ph_f, bas, nv, lv)
                    globals()['ECUT'] = ECUT0
                    dU = sum(o[k]['dU'] for k in o)
                    xU = sum(o[k]['xU'] for k in o)
                    bU = sum(o[k]['bU'] for k in o)
                    print(f'     {nm}: без цепочки против Р-203 в том же наборе: прямой {dU / o2["d"] - 1:+.1e}, переставленный {xU / o2["x"] - 1:+.1e}, '
                          f'занятое место {bU / o2["e2"] - 1:+.1e}; множитель прямого против coef {cdiff:.1e}; '
                          f'Р-203 (этот набор) {(o2["d"] + o2["x"] + o2["e2"]) * HC:8.1f}, разность цепочки {dE * HC:+8.1f} см⁻¹', flush=True)
                else:
                    print(f'     {nm}: разность цепочки {dE * HC:+8.1f} см⁻¹ (по k: {", ".join(f"{b:+.1f}" for b in byk)}); '
                          f'множитель прямого против coef {cdiff:.1e}; наибольший знаменатель {fmax:+.3f}', flush=True)
            del chs
        print(f'  {sys_}: {time.time() - t0:.0f} с', flush=True)

    # (4) сходимость по верху на измеряемых местах La²⁺ — только отношения, без самих чисел
    t0 = time.time()
    core = cores['Xe']
    q, Ef, ph_f, itf, cf, bas, ov = prepare(57, core)
    res = {}
    for ec in (10.0, 30.0, 100.0):
        chs, info = build(core, Ef, ph_f, bas, ec, 9)
        for nv, lv in ((5, 2), (4, 3)):
            ev, phv, o, fmax, cdiff = valence(core, Ef, ph_f, bas, nv, lv, chs, ec)
            res[(ec, nv, lv)] = (dsum(o), dsum(o, [k for k in o if k <= 4]), fmax)
        del chs
        print(f'  La2+ Δ < {ec:g}: размер по k {[i[1] for i in info]}; наименьшее Ω² {min(i[5] for i in info):.4f}; {time.time() - t0:.0f} с', flush=True)
    for nv, lv in ((5, 2), (4, 3)):
        a10, a30, a100 = res[(10.0, nv, lv)], res[(30.0, nv, lv)], res[(100.0, nv, lv)]
        print(f'  La2+ {nv}{letters[lv]}: разность цепочки Δ < 10 / Δ < 100: {a10[0] / a100[0]:.3f}; Δ < 30 / Δ < 100: {a30[0] / a100[0]:.3f}; '
              f'доля k ≤ 4 при Δ < 100: {a100[1] / a100[0]:.3f}; наибольший знаменатель {a100[2]:+.3f}', flush=True)
    print(f'  La2+: {time.time() - t0:.0f} с')

# ---------- счёт ----------
MEAS2 = [('Ca+', '3d'), ('Sc2+', '3d'), ('Ti3+', '3d'), ('Sr+', '4d'), ('Y2+', '4d'), ('Zr3+', '4d'),
         ('Ba+', '5d'), ('La2+', '5d'), ('Ce3+', '5d'), ('La2+', '4f'), ('Ce3+', '4f')]
if MODE_B in ('run', 'all'):
    # Р-203, вариант З — из его вывода (atom_delay_output.txt, коммит 2ae3b37), с точностью 1 см⁻¹
    prevZ, prevP, cur = {}, {}, None
    for line in open(os.path.join(here, 'atom_delay_output.txt'), encoding='utf-8').read().split('\n'):
        mm = re.match(r'^  (\S+): итераций ядра', line)
        if mm:
            cur = mm.group(1)
            prevZ[cur], prevP[cur] = {}, {}
            continue
        mm = re.match(r'^    (\d[spdf]): прямой З\s+(-?\d+) .*переставленный З\s+(-?\d+) .*занятое место\s+([+-]?\d+) см', line)
        if mm and cur:
            prevP[cur][mm.group(1)] = tuple(int(mm.group(i)) for i in (2, 3, 4))
            continue
        mm = re.match(r'^    З\s*: нижнее (\S+); ионизация\s+(-?\d+) \(\s*-?\d+\); над нижним: (.*)$', line)
        if mm and cur:
            for s_, v_ in re.findall(r'(\d[spdf])\s+(-?\d+) \(\s*-?\d+\)', mm.group(3)):
                prevZ[cur][s_] = -int(mm.group(2)) + int(v_)
    print(f'\n=== Ш — второй порядок с цепочкой (В-525 шаг б): Р-203 (З) + разность «с цепочкой − без»; пары цепочки с разностью уровней Δ < {EC:g} ат. ед. (места внешнего электрона ниже {EC:g}), ранги k ≤ {KC}')
    keys = ('З', 'Ш')
    rat = {kk: [] for kk in keys}
    r2 = {kk: {} for kk in keys}
    other = {kk: [] for kk in keys}
    match = {kk: 0 for kk in keys}
    ncase = 0
    shares, flagged = [], []
    for sys_, (Z, cname, lev, lim) in data.items():
        if ONLY_B and sys_ not in ONLY_B:
            continue
        t0 = time.time()
        core = cores[cname]
        q, Ef, ph_f, itf, cf, bas, ov = prepare(Z, core)
        chs, info = build(core, Ef, ph_f, bas, EC, KC)
        res = {kk: {} for kk in keys}
        lines = []
        for nv, lv in outer[cname]:
            name = f'{nv}{letters[lv]}'
            ev, phv, o, fmax, cdiff = valence(core, Ef, ph_f, bas, nv, lv, chs, EC)
            dd = sum(o[k]['dR'] - o[k]['dU'] for k in o) * HC
            xx = sum(o[k]['xR'] - o[k]['xU'] for k in o) * HC
            bb = sum(o[k]['bR'] - o[k]['bU'] for k in o) * HC
            dE = dd + xx + bb
            byk = [dsum(o, [k]) * HC for k in range(min(KC, 3) + 1)] + [dsum(o, [k for k in o if k >= 4]) * HC]
            e2 = sum(prevP[sys_][name])
            res['З'][name] = prevZ[sys_][name]
            res['Ш'][name] = prevZ[sys_][name] + dE
            shares.append((f'{sys_} {name}', dE / e2))
            fl = fmax > -0.02
            if fl:
                flagged.append(f'{sys_} {name}')
            lines.append(f'    {name}: E⁽²⁾ Р-203 {e2:8.0f} (прямой {prevP[sys_][name][0]:8.0f}, переставленный {prevP[sys_][name][1]:7.0f}, занятое место {prevP[sys_][name][2]:+6.0f}); '
                         f'цепочка: прямой {dd:+7.0f}, переставленный {xx:+6.0f}, занятое место {bb:+6.0f}, всего {dE:+7.0f} см⁻¹ ({dE / e2:+.3f} от E⁽²⁾); '
                         f'по k 0, 1, 2, 3, ≥4: {", ".join(f"{b:+.0f}" for b in byk)}; наибольший знаменатель {fmax:+.3f}{" РЕЗОНАНС" if fl else ""}')
        low_d = min(lev, key=lambda s: lev[s])
        print(f'\n  {sys_}: размер цепочки по k {[i[1] for i in info]}; несимметрия до {max(i[2] for i in info):.1e}; наименьшее Ω² {min(i[5] for i in info):.4f}; '
              f'нижнее по данным {low_d}, предел {lim:.0f}; {time.time() - t0:.0f} с')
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
        del chs
        sys.stdout.flush()
    print()
    m1 = {}
    for kk in keys:
        v = np.array([x for _, x in rat[kk]])
        m1[kk] = np.mean(np.abs(v))
        print(f'  мерка 1 — {kk}: среднее (s − 1) {v.mean():+.4f}, среднее |s − 1| {m1[kk]:.4f}; наименьшее {1 + v.min():.3f} ({rat[kk][int(v.argmin())][0]}), '
              f'наибольшее {1 + v.max():.3f} ({rat[kk][int(v.argmax())][0]})')
    v = np.array([x for _, x in rat['Ш']])
    if v.min() >= -0.01 and v.max() <= 0.01:
        verdict1 = 'закрывает s до 1 %'
    elif m1['Ш'] < m1['З']:
        verdict1 = 'лучше'
    else:
        verdict1 = 'не лучше'
    print(f'  мерка 1 (Ш): {verdict1}')
    m2 = {}
    for kk in keys:
        vals = r2[kk]
        m2[kk] = np.mean([abs(x - 1) for x in vals.values()])
        print(f'  мерка 2 — {kk}: среднее |d, f − 1| по {len(vals)} {m2[kk]:.4f}; ' + ', '.join(f'{a} {b} {x:.3f}' for (a, b), x in vals.items()))
    if r2['Ш'] and all(abs(x - 1) <= 0.03 for x in r2['Ш'].values()):
        verdict2 = 'закрывает d, f до 3 %'
    elif m2['Ш'] <= 0.5 * m2['З']:
        verdict2 = 'уменьшает остаток вдвое и больше'
    elif m2['Ш'] < m2['З']:
        verdict2 = 'уменьшает'
    else:
        verdict2 = 'нет'
    print(f'  мерка 2 (Ш): {verdict2}')
    print(f'  мерка 3 — нижнее место против данных (из {ncase}): ' + ', '.join(f'{kk} {match[kk]}' for kk in keys))
    sh = np.array([x for _, x in shares])
    print(f'  сведения: разность цепочки / E⁽²⁾ Р-203 — от {sh.min():+.3f} ({shares[int(sh.argmin())][0]}) до {sh.max():+.3f} ({shares[int(sh.argmax())][0]}); '
          f'резонансы: {", ".join(flagged) if flagged else "нет"}')
    print('  сведения — прочие d, f (Ш): ' + ', '.join(other['Ш']))
