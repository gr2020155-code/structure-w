# Точное А-39 у ядра для внешнего электрона. Правила: atom_relat_rules_2026-12-09.md (коммит db2b97f).
# Ядро и внешний электрон — как в atom_exchange.py (Р-200); поправка первым порядком по (v/c)².
# К1: −(α²/8)⟨p⁴⟩ (только А-39). К2: К1 + (α²/8)⟨∇²V⟩ + (α²/2)⟨(1/r)dV/dr⟩⟨L·S⟩, j = ℓ − ½ (вид двух добавок — мост).
import sys, os
import numpy as np

N_ARG = sys.argv[1] if len(sys.argv) > 1 else '2500'
MODE_R = sys.argv[2] if len(sys.argv) > 2 else 'all'
ONLY = sys.argv[3].split(',') if len(sys.argv) > 3 else None
here = os.path.dirname(os.path.abspath(__file__))
sys.argv = ['atom_exchange.py', N_ARG, 'none']
exec(open(os.path.join(here, 'atom_exchange.py'), encoding='utf-8').read())

AL = 1 / 137.035999


def p4(ph, l):
    """⟨p⁴⟩ = ∫ r⁻² [−φ_xx + (ℓ+½)²φ]² dx, тем же разностным шаблоном, что в diag_of"""
    w = (2 * ph - np.roll(ph, 1) - np.roll(ph, -1)) / h ** 2 + (l + 0.5) ** 2 * ph
    w[0] = (2 * ph[0] - ph[0] * np.exp(-(l + 0.5) * h) - ph[1]) / h ** 2 + (l + 0.5) ** 2 * ph[0]
    w[-1] = (2 * ph[-1] - ph[-2]) / h ** 2 + (l + 0.5) ** 2 * ph[-1]
    return h * np.sum(w ** 2 / rr ** 2)


def corrections(Z, ph, l, core=(), q=None, phc=None):
    """возвращает (К1, член у ядра, член момента при j = ℓ − ½) в ат. ед."""
    mv = -AL ** 2 / 8 * p4(ph, l)
    rho_term = 0.0
    qenc = np.zeros(N)
    for t in core:
        rho_term += q[t] * h * np.sum(rr * phc[t] ** 2 * ph ** 2)  # 4π⟨ρ_e⟩
        qenc += q[t] * np.cumsum(h * B * phc[t] ** 2)
    if l == 0:
        c = ph[0] / np.sqrt(rr[0]) * (1 + Z * rr[0])  # P/r у центра
        dar = AL ** 2 / 8 * (Z * c * c - rho_term)
        so = 0.0
    else:
        dar = -AL ** 2 / 8 * rho_term
        ls = -(l + 1) / 2
        so = AL ** 2 / 2 * h * np.sum((Z - qenc) * ph ** 2 / rr) * ls
    return mv, dar, so


def dirac4(Z, n, j):
    return -(Z ** 4 * AL ** 2 / (2 * n ** 4)) * (n / (j + 0.5) - 0.75)


if MODE_R in ('check', 'all'):
    print(f'сетка N = {N}; α = 1/{1 / AL:.6f}')
    for Zt in (1, 55):
        out = []
        res = {}
        for k, l, j in ((1, 0, 0.5), (2, 0, 0.5), (2, 1, 0.5), (2, 1, 1.5)):
            e, ph = local_state(-Zt / rr, k, l, -Zt * Zt / (2 * k * k) * 1.001)
            mv, dar, so = corrections(Zt, ph, l)
            if l > 0 and j > l:
                so = so * l / (-(l + 1))  # ⟨L·S⟩ = ℓ/2 для j = ℓ + ½
            tot = mv + dar + so
            res[(k, l, j)] = tot
            out.append(f'{k}{letters[l]}{int(2 * j)}/2 {tot:.6e} (Дирак до (αZ)⁴ {dirac4(Zt, k, j):.6e}, {abs(tot / dirac4(Zt, k, j) - 1):.1e})')
        fs = (res[(2, 1, 1.5)] - res[(2, 1, 0.5)]) * HC
        print(f'проверка водорода Z = {Zt}: ' + '; '.join(out))
        print(f'   2P3/2 − 2P1/2 = {fs:.5f} см⁻¹ = {fs * 29979.2458:.1f} МГц (α²Z⁴/32: {AL ** 2 * Zt ** 4 / 32 * HC:.5f} см⁻¹)', flush=True)

if MODE_R in ('run', 'all'):
    print('\n=== Внешний электрон: Р-200 (без поправки), К1 (только точное А-39), К2 (А-39 и собственная половина)')
    keys = ('Р-200', 'К1', 'К2')
    rat = {kk: [] for kk in keys}
    heavy = {kk: [] for kk in keys}
    match = {kk: 0 for kk in keys}
    ncase = 0
    for sys_, (Z, cname, lev, lim) in data.items():
        if ONLY and sys_ not in ONLY:
            continue
        core = cores[cname]
        q, u, Eh, ph_h, ith, ch = scf_hartree(Z, core)
        q, Ef, ph_f, itf, cf = scf_hf(Z, core, Eh, ph_h)
        res = {kk: {} for kk in keys}
        corr = {}
        for k, l in outer[cname]:
            F = fock(Z, l, core, ph_f, q)
            Vd = -Z / rr + sum(q[t] * u_of_phi(ph_f[t]) for t in core)
            e, ph = dense_state(F, k, l, wkb_guess(Vd, k, l) * 1.02)
            mv, dar, so = corrections(Z, ph, l, core, q, ph_f)
            s = f'{k}{letters[l]}'
            res['Р-200'][s] = e * HC
            res['К1'][s] = (e + mv) * HC
            res['К2'][s] = (e + mv + dar + so) * HC
            corr[s] = (mv * HC, dar * HC, so * HC)
        low_d = min(lev, key=lambda s: lev[s])
        print(f'\n  {sys_}: итераций ядра {itf}{"" if cf else " НЕ СОШЛОСЬ"}; данные: нижнее {low_d}, предел {lim:.0f}')
        print('    добавки, см⁻¹ (А-39 / у ядра / момент): ' + ', '.join(f'{s} {a:+.0f}/{b:+.0f}/{c:+.0f}' for s, (a, b, c) in corr.items()))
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
                    rat[kk].append(ddat / dm - 1)
                    if sys_ in ('Cs', 'Ba+', 'La2+', 'Ce3+'):
                        heavy[kk].append(ddat / dm - 1)
            print(f'    {kk:5s}: нижнее {low}; ионизация {-Eo[low]:8.0f} ({lim:8.0f}); над нижним: {rel}')
            print(f'           глубина данные / модель: ' + ', '.join(dd))
            if sys_ != 'Na':
                match[kk] += (low == low_d)
        if sys_ != 'Na':
            ncase += 1
        sys.stdout.flush()
    print('\n  мерка 1 — среднее (отношение глубины s − 1): ' + ', '.join(f'{kk} {np.mean(rat[kk]):.3f}' for kk in keys))
    if heavy['Р-200']:
        h0 = np.mean(heavy['Р-200'])
        for kk in ('К1', 'К2'):
            sh = 1 - np.mean(heavy[kk]) / h0
            print(f'  мерка 2 — тяжёлые (Cs, Ba⁺, La²⁺, Ce³⁺): остаток s − 1 {h0:.3f} → {np.mean(heavy[kk]):.3f} в {kk}, убрано {sh:.2f}' +
                  (f' — {"заметно закрывает остаток тяжёлых" if sh > 1 / 3 else "мало, главный остаток — пара сверх определителя"}' if kk == 'К2' else ''))
    print(f'  мерка 3 — нижнее место против данных (из {ncase}): ' + ', '.join(f'{kk} {match[kk]}' for kk in keys))
