# Обмен — модельный мост (Хартри–Фок). Правила: atom_exchange_rules_2026-12-08.md (коммит 35bce92).
# Внутренняя часть — заполненные оболочки, прямое поле + обмен; внешний электрон — в поле готовой внутренней части.
# Для сравнения тем же кодом — волна без обмена («себя не закрывает»).
import sys
import numpy as np
from math import factorial as fct
from scipy.linalg import lu_factor, lu_solve, ldl
import scipy.sparse as sps
from scipy.sparse.linalg import eigsh
from scipy.optimize import brentq

HC = 219474.6313705
N = int(sys.argv[1]) if len(sys.argv) > 1 and sys.argv[1].isdigit() else 2500
MODE = sys.argv[2] if len(sys.argv) > 2 else 'all'
x = np.linspace(np.log(1e-6), np.log(300.0), N)
rr = np.exp(x)
h = x[1] - x[0]
OFF = -0.5 / h ** 2
B = rr ** 2
ABSD = np.abs(x[:, None] - x[None, :])
XMAX = np.maximum.outer(x, x)
letters = 'spdf'


def diag_of(l, V):
    d = 1 / h ** 2 + (l + 0.5) ** 2 / 2 + rr ** 2 * V
    d[0] += OFF * np.exp(-(l + 0.5) * h)  # у центра φ ∝ r^(ℓ+½)
    return d


def nodes(ph):
    # хвост ниже 10⁻⁴ от наибольшего не считаем: обмен даёт там слабую примесь других петель
    big = np.abs(ph) > 1e-4 * np.abs(ph).max()
    s = np.sign(ph[big])
    return int(np.sum(s[1:] != s[:-1]))


def normalize(ph):
    ph = ph / np.sqrt(h * np.sum(B * ph ** 2))
    i = int(np.argmax(np.abs(ph) > 1e-7 * np.abs(ph).max()))
    return ph * np.sign(ph[i])


def u_of_phi(ph):
    w = h * B * ph ** 2
    cw = np.cumsum(w)
    cwr = np.cumsum(w / rr)
    return cw / rr + (cwr[-1] - cwr)


def wkb_guess(V, k, l):
    M2 = (l + 0.5) ** 2
    target = np.pi * (k - l - 0.5)

    def act(E):
        Q = 2 * (E - V) - M2 / rr ** 2
        return np.sum(np.sqrt(np.maximum(Q, 0)) * rr) * h

    lo = np.min(V + M2 / (2 * rr ** 2)) + 1e-12
    hi = -1e-7
    if act(hi) < target:
        return hi
    return brentq(lambda E: act(E) - target, lo, hi)


def sparse_state(V, k, l, guess):
    d = diag_of(l, V)
    A = sps.diags([OFF * np.ones(N - 1), d, OFF * np.ones(N - 1)], [-1, 0, 1], format='csc')
    Bm = sps.diags(B, 0, format='csc')
    want = k - l - 1
    for kk in (1, 3, 6, 10):
        vals, vecs = eigsh(A, k=kk, M=Bm, sigma=guess, which='LM')
        for j in np.argsort(vals):
            if nodes(vecs[:, j]) == want:
                return vals[j], normalize(vecs[:, j])
    return None


def local_state(V, k, l, guess=None):
    res = sparse_state(V, k, l, guess) if guess is not None else None
    if res is None:
        res = sparse_state(V, k, l, wkb_guess(V, k, l) * 1.001)
    if res is None:
        raise RuntimeError(f'нет места {k}{letters[l]}')
    return res


def tj2(l1, l2, l3):
    L = l1 + l2 + l3
    if L % 2 or l3 > l1 + l2 or l3 < abs(l1 - l2):
        return 0.0
    g = L // 2
    return fct(L - 2 * l1) * fct(L - 2 * l2) * fct(L - 2 * l3) / fct(L + 1) * \
        (fct(g) / (fct(g - l1) * fct(g - l2) * fct(g - l3))) ** 2


def fock(Z, l, core, ph, q):
    Vd = -Z / rr + sum(q[t] * u_of_phi(ph[t]) for t in core)
    F = np.zeros((N, N))
    i = np.arange(N)
    F[i, i] = diag_of(l, Vd)
    F[i[:-1], i[1:]] = OFF
    F[i[1:], i[:-1]] = OFF
    lmax = max(t[1] for t in core)
    for kk in range(0, l + lmax + 1):
        rows = []
        for t in core:
            c = (2 * t[1] + 1) * tj2(l, kk, t[1])
            if c > 0:
                rows.append(np.sqrt(c * h) * B * ph[t])
        if rows:
            Am = np.array(rows)
            F -= (Am.T @ Am) * np.exp(-kk * ABSD - XMAX)
    return F


def inv_iter(F, sigma, v0):
    lu = lu_factor(F - sigma * np.diag(B), check_finite=False)
    v = v0.copy() if v0 is not None else np.random.default_rng(1).standard_normal(N)
    e_old = None
    for _ in range(60):
        y = lu_solve(lu, B * v, check_finite=False)
        v = y / np.sqrt(np.sum(B * y * y))
        e = float(v @ (F @ v))
        if e_old is not None and abs(e - e_old) < 1e-13 * max(1.0, abs(e)):
            break
        e_old = e
    return e, v


def count_below(F, s):
    """сколько мест канала лежит ниже s (инерция F − sB, разложение LDLᵀ)"""
    _, D, _ = ldl(F - s * np.diag(B))
    n, i = 0, 0
    while i < N:
        if i + 1 < N and D[i, i + 1] != 0:
            n += int(np.sum(np.linalg.eigvalsh(D[i:i + 2, i:i + 2]) < 0))
            i += 2
        else:
            n += int(D[i, i] < 0)
            i += 1
    return n


def dense_state(F, k, l, sigma, v0=None):
    want = k - l - 1
    e, v = inv_iter(F, sigma, v0)
    if nodes(v) == want:
        return e, normalize(v)
    # исправление метода (прогоны 1 и 2 упали на La²⁺ 4f: поиск у ближайшего места застревал на 5f):
    # место номер want находится делением пополам по счёту мест ниже s, затем обратные итерации
    lo, hi = -2.0 * np.max(np.abs(np.diag(F) / B)[:5]) - 10.0, -1e-6
    lo = min(lo, sigma * 4)
    while count_below(F, lo) > want:
        lo *= 2
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if count_below(F, mid) > want:
            hi = mid
        else:
            lo = mid
        if hi - lo < 1e-4 * max(1.0, abs(mid)):
            break
    e, v = inv_iter(F, 0.5 * (lo + hi), None)
    if nodes(v) == want:
        return e, normalize(v)
    raise RuntimeError(f'обмен: нет места {k}{letters[l]}')


def scf_hartree(Z, core):
    q = {s: 2 * (2 * s[1] + 1) for s in core}
    u = {s: np.zeros(N) for s in core}
    E = {s: -Z * Z / (2 * s[0] ** 2) for s in core}
    ph = {}
    for it in range(600):
        newu, dE = {}, 0.0
        for s in core:
            V = -Z / rr + sum((q[t] - (t == s)) * u[t] for t in core)
            e, p = local_state(V, s[0], s[1], E[s] - 1e-3 * abs(E[s]))
            dE = max(dE, abs(e - E[s]) / abs(e))
            E[s], ph[s] = e, p
            newu[s] = u_of_phi(p)
        mix = 1.0 if it == 0 else 0.2
        u = {s: mix * newu[s] + (1 - mix) * u[s] for s in core}
        if it > 0 and dE < 1e-8:
            return q, u, E, ph, it, True
    return q, u, E, ph, it, False


def scf_hf(Z, core, E0, ph0):
    q = {s: 2 * (2 * s[1] + 1) for s in core}
    E, ph = dict(E0), dict(ph0)
    ls = sorted(set(s[1] for s in core))
    Fold = {}
    for it in range(400):
        dE, newph = 0.0, {}
        for l in ls:
            Fb = fock(Z, l, core, ph, q)
            F = Fb if l not in Fold else 0.5 * Fb + 0.5 * Fold[l]
            Fold[l] = F
            for s in [t for t in core if t[1] == l]:
                e, p = dense_state(F, s[0], l, E[s] - 1e-4 * abs(E[s]), ph[s])
                dE = max(dE, abs(e - E[s]) / abs(e))
                E[s], newph[s] = e, p
        ph = newph
        if it > 1 and dE < 1e-8:
            return q, E, ph, it, True
    return q, E, ph, it, False


def outer_hf(Z, core, q, ph, k, l):
    F = fock(Z, l, core, ph, q)
    Vd = -Z / rr + sum(q[t] * u_of_phi(ph[t]) for t in core)
    g = wkb_guess(Vd, k, l)
    return dense_state(F, k, l, g * 1.02)[0]


def outer_hartree(Z, core, q, u, k, l):
    V = -Z / rr + sum(q[t] * u[t] for t in core)
    return local_state(V, k, l)[0]


cores = {
    'Ne': [(1, 0), (2, 0), (2, 1)],
    'Ar': [(1, 0), (2, 0), (2, 1), (3, 0), (3, 1)],
    'Kr': [(1, 0), (2, 0), (2, 1), (3, 0), (3, 1), (3, 2), (4, 0), (4, 1)],
    'Xe': [(1, 0), (2, 0), (2, 1), (3, 0), (3, 1), (3, 2), (4, 0), (4, 1), (4, 2), (5, 0), (5, 1)],
}
outer = {'Ne': [(3, 0), (3, 1), (3, 2)], 'Ar': [(4, 0), (4, 1), (3, 2), (4, 3)],
         'Kr': [(5, 0), (5, 1), (4, 2), (4, 3)], 'Xe': [(6, 0), (6, 1), (5, 2), (4, 3)]}
data = {
    'Na': (11, 'Ne', {'3s': 0, '3p': 16956.17, '3d': 29172.84}, 41449.45),
    'K': (19, 'Ar', {'4s': 0, '4p': 12985.19, '3d': 21534.68, '4f': 28127.85}, 35009.81),
    'Ca+': (20, 'Ar', {'4s': 0, '4p': 25191.51, '3d': 13650.19, '4f': 68056.91}, 95751.87),
    'Sc2+': (21, 'Ar', {'3d': 0, '4s': 25539.32, '4p': 62104.30, '4f': 136873.87}, 199677.37),
    'Ti3+': (22, 'Ar', {'3d': 0, '4s': 80388.92, '4p': 127921.36, '4f': 236135.29}, 348973.3),
    'Rb': (37, 'Kr', {'5s': 0, '5p': 12578.95, '4d': 19355.20, '4f': 26792.09}, 33690.81),
    'Sr+': (38, 'Kr', {'5s': 0, '5p': 23715.19, '4d': 14555.90, '4f': 60990.04}, 88965.18),
    'Y2+': (39, 'Kr', {'4d': 0, '5s': 7467.10, '5p': 41401.46, '4f': 101088.23}, 165540.5),
    'Zr3+': (40, 'Kr', {'4d': 0, '5s': 38258.35, '5p': 81976.50, '4f': 159066.75}, 277602.8),
    'Cs': (55, 'Xe', {'6s': 0, '6p': 11178.27, '5d': 14499.26, '4f': 24472.05}, 31406.47),
    'Ba+': (56, 'Xe', {'6s': 0, '6p': 20261.56, '5d': 4873.85, '4f': 48258.62}, 80686.30),
    'La2+': (57, 'Xe', {'5d': 0, '4f': 7195.14, '6s': 13591.14, '6p': 42015.04}, 154675.0),
    'Ce3+': (58, 'Xe', {'4f': 0, '5d': 49737.0, '6s': 86602.0, '6p': 122585.0}, 297670.0),
}
qch = {'Na': 1, 'K': 1, 'Ca+': 2, 'Sc2+': 3, 'Ti3+': 4, 'Rb': 1, 'Sr+': 2, 'Y2+': 3, 'Zr3+': 4,
       'Cs': 1, 'Ba+': 2, 'La2+': 3, 'Ce3+': 4}


def depth(Ecm, k, qq):
    return Ecm + HC * qq * qq / (2 * k * k)


if MODE in ('check', 'all'):
    print(f'сетка N = {N}')
    for Zt in (1, 58):
        out = []
        for k, l in ((1, 0), (2, 1), (3, 2), (4, 3), (6, 0)):
            ex = -Zt * Zt / (2 * k * k)
            out.append(f'{k}{letters[l]} {abs(local_state(-Zt / rr, k, l, ex * 1.001)[0] / ex - 1):.1e}')
        print(f'проверка водорода, Z = {Zt} (относительная ошибка):', ', '.join(out))
    ref = {'Ne': (10, {(1, 0): -32.7724, (2, 0): -1.9304, (2, 1): -0.8504}),
           'Ar': (18, {(1, 0): -118.6104, (2, 0): -12.3221, (2, 1): -9.5715, (3, 0): -1.2774, (3, 1): -0.5910})}
    for nm, (Zt, rf) in ref.items():
        q, u, Eh, ph, ith, ch = scf_hartree(Zt, cores[nm])
        q, Ef, ph, itf, cf = scf_hf(Zt, cores[nm], Eh, ph)
        print(f'проверка ХФ {nm} (итераций {itf}{"" if cf else " НЕ СОШЛОСЬ"}): ' +
              ', '.join(f'{s[0]}{letters[s[1]]} {Ef[s]:.4f} ({rf[s]:.4f}, {abs(Ef[s] / rf[s] - 1):.0e})' for s in cores[nm]))
    for nm, Zt, cn, refo in (('Na', 11, 'Ne', {(3, 0): -0.1820, (3, 1): -0.1095}), ('K', 19, 'Ar', {(4, 0): -0.1475})):
        q, u, Eh, ph, ith, ch = scf_hartree(Zt, cores[cn])
        q, Ef, ph, itf, cf = scf_hf(Zt, cores[cn], Eh, ph)
        print(f'проверка ХФ, внешний {nm}: ' + ', '.join(f'{k}{letters[l]} {outer_hf(Zt, cores[cn], q, ph, k, l):.4f} ({v:.4f})' for (k, l), v in refo.items()), flush=True)

if MODE in ('run', 'all'):
    print('\n=== Внешний электрон: без обмена (волна, «себя не закрывает») и с обменом (Хартри–Фок)')
    rat = {'без': [], 'с': []}
    match = {'без': 0, 'с': 0}
    ncase = 0
    only = sys.argv[3].split(',') if len(sys.argv) > 3 else None
    for sys_, (Z, cname, lev, lim) in data.items():
        if only and sys_ not in only:
            continue
        core = cores[cname]
        q, u, Eh, ph_h, ith, ch = scf_hartree(Z, core)
        q, Ef, ph_f, itf, cf = scf_hf(Z, core, Eh, ph_h)
        res = {}
        for key in ('без', 'с'):
            res[key] = {f'{k}{letters[l]}': (outer_hartree(Z, core, q, u, k, l) if key == 'без' else outer_hf(Z, core, q, ph_f, k, l)) * HC
                        for k, l in outer[cname]}
        low_d = min(lev, key=lambda s: lev[s])
        print(f'\n  {sys_}: итераций без обмена {ith}{"" if ch else " НЕ СОШЛОСЬ"}, с обменом {itf}{"" if cf else " НЕ СОШЛОСЬ"}; данные: нижнее {low_d}, предел {lim:.0f}')
        for key in ('без', 'с'):
            Eo = res[key]
            low = min(Eo, key=lambda s: Eo[s])
            rel = ', '.join(f'{s} {Eo[s] - Eo[low]:8.0f} ({lev[s] - lev[low_d]:8.0f})' for s in lev)
            dd = []
            for s in lev:
                k = int(s[0])
                dm = depth(Eo[s], k, qch[sys_])
                ddat = depth(-lim + lev[s], k, qch[sys_])
                dd.append(f'{s} {ddat / dm:.3f}' if abs(dm) > 1000 else f'{s} {ddat - dm:+.0f}см')
                if s[1] == 's':
                    rat[key].append(ddat / dm - 1)
            print(f'    {key:3s} обмена: нижнее {low}; ионизация {-Eo[low]:8.0f} ({lim:8.0f}); над нижним: {rel}')
            print(f'               глубина данные / модель: ' + ', '.join(dd))
            if sys_ != 'Na':
                match[key] += (low == low_d)
        if sys_ != 'Na':
            ncase += 1
        sys.stdout.flush()
    m0, m1 = np.mean(rat['без']), np.mean(rat['с'])
    print(f'\n  среднее (отношение глубины s − 1): без обмена {m0:.3f}, с обменом {m1:.3f}; доля убранного недобора {1 - m1 / m0:.2f}')
    print(f'  «обмен закрывает недобор s» (доля > ½): {"да" if 1 - m1 / m0 > 0.5 else "нет"}')
    print(f'  нижнее место против данных (из {ncase}): без обмена {match["без"]}, с обменом {match["с"]} —',
          'ставит на место' if match['с'] == ncase else ('почти' if match['с'] == ncase - 1 else 'нет'))
