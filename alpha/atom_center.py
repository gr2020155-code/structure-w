# Поле у центра, потом момент петли (автор 08.12: «Оба варианта по необходимой очередности»)
# Правила: atom_center_rules_2026-12-08.md (коммит 1da58af). Петлевая часть — как atom_through.py (А-158).
import numpy as np
from scipy.optimize import brentq

HC = 219474.6313705  # см⁻¹ на хартри
r = np.logspace(-6, np.log10(400), 8000)
lr = np.log(r)
NT = 400
th = (np.arange(NT) + 0.5) * np.pi / NT
sth = np.sin(th)


def vfun(V, x):
    out = np.interp(np.log(np.maximum(x, r[0])), lr, V)
    small = x < r[0]
    out[small] = V[0] * r[0] / x[small]
    return out


def regions(E, V, M):
    Q = 2 * (E - V) - M * M / (r * r)
    pos = Q > 0
    if not pos.any():
        return []
    idx = np.flatnonzero(np.diff(np.concatenate(([0], pos.astype(int), [0]))))
    out = []
    for i, j in zip(idx[0::2], idx[1::2]):
        a = 0.0 if i == 0 else r[i - 1] + (r[i] - r[i - 1]) * (-Q[i - 1]) / (Q[i] - Q[i - 1])
        b = r[-1] if j == len(r) else r[j - 1] + (r[j] - r[j - 1]) * (-Q[j - 1]) / (Q[j] - Q[j - 1])
        out.append((a, b))
    return out


def on_loop(E, V, M, a, b):
    x = a + (b - a) * (1 - np.cos(th)) / 2
    Q = 2 * (E - vfun(V, x)) - M * M / (x * x)
    p = np.sqrt(np.maximum(Q, 1e-300))
    return x, p


def action(E, V, M):
    # петля проходит сквозь запретную зону (А-158): замыкание — сумма по всем разрешённым областям
    total, regs = 0.0, []
    for a, b in regions(E, V, M):
        x, p = on_loop(E, V, M, a, b)
        total += np.sum(p * sth) * (b - a) / 2 * np.pi / NT
        regs.append((a, b))
    return total, regs


def Mg(l, var):
    if var == 'Ш2':
        return l + 0.5, 0.5
    if var == 'Ш3':
        return float(l), 1.0
    m = np.sqrt(l * (l + 1))
    return m, l + 1 - m


def circ(V, M):
    # круговая петля: дно ямы V + M²/2r², уточнённое параболой по трём точкам (по ln r)
    W = V + M * M / (2 * r * r)
    i = int(np.clip(np.argmin(W), 1, len(r) - 2))
    y0, y1, y2 = W[i - 1], W[i], W[i + 1]
    den = y0 - 2 * y1 + y2
    t = 0.5 * (y0 - y2) / den if den > 0 else 0.0
    t = float(np.clip(t, -1, 1))
    x = np.exp(lr[i] + t * (lr[i + 1] - lr[i]))
    return x, y1 - 0.25 * (y0 - y2) * t


def level(V, k, l, var):
    M, g = Mg(l, var)
    target = np.pi * (k - l - 1 + g)
    lo = np.min(V + M * M / (2 * r * r)) + 1e-12
    hi = -1e-9
    if action(hi, V, M)[0] < target:
        return None
    return brentq(lambda E: action(E, V, M)[0] - target, lo, hi, xtol=1e-11, rtol=1e-13, maxiter=200)


def u_of(V, E, l, var):
    """потенциал одного электрона петли: заряд по времени во всех областях (одна нормировка)"""
    M, _ = Mg(l, var)
    xs, ws = [], []
    for a, b in action(E, V, M)[1]:
        x, p = on_loop(E, V, M, a, b)
        xs.append(x)
        ws.append(sth / p * (b - a) / 2)
    x, w = np.concatenate(xs), np.concatenate(ws)
    w = w / w.sum()
    o = np.argsort(x)
    x, w = x[o], w[o]
    idx = np.searchsorted(x, r, side='right')
    cw = np.concatenate(([0.0], np.cumsum(w)))
    cwr = np.concatenate(([0.0], np.cumsum(w / x)))
    return cw[idx] / r + (cwr[-1] - cwr[idx])


letters = 'spdf'
cores = {
    'Ne': [(1, 0), (2, 0), (2, 1)],
    'Ar': [(1, 0), (2, 0), (2, 1), (3, 0), (3, 1)],
    'Kr': [(1, 0), (2, 0), (2, 1), (3, 0), (3, 1), (3, 2), (4, 0), (4, 1)],
    'Xe': [(1, 0), (2, 0), (2, 1), (3, 0), (3, 1), (3, 2), (4, 0), (4, 1), (4, 2), (5, 0), (5, 1)],
}
outer = {'Ne': [(3, 0), (3, 1), (3, 2)], 'Ar': [(4, 0), (4, 1), (3, 2), (4, 3)],
         'Kr': [(5, 0), (5, 1), (4, 2), (4, 3)], 'Xe': [(6, 0), (6, 1), (5, 2), (4, 3)]}
# данные Д-124 и Д-123: энергии нижних уровней, см⁻¹, и предел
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


def scf(Z, core, c):
    # согласованный счёт; подмешивание 0,1 (исправление метода после прогона 1: при 0,5 — раскачка)
    n = {s: 2 * (2 * s[1] + 1) for s in core}
    u = {s: np.zeros_like(r) for s in core}
    E = {s: None for s in core}
    for it in range(600):
        newu, dE = {}, 0.0
        for s in core:
            V = -Z / r + sum((n[t] - (t == s)) * u[t] for t in core)
            e = level(V, s[0], s[1], c)
            if e is None:
                raise RuntimeError(f'нет места {s} при Z = {Z}')
            dE = max(dE, abs(e - E[s]) / abs(e) if E[s] is not None else 1.0)
            E[s] = e
            newu[s] = u_of(V, e, s[1], c)
        mix = 1.0 if it == 0 else 0.1
        u = {s: mix * newu[s] + (1 - mix) * u[s] for s in core}
        if dE < 1e-8:
            return u, n, E, it, True
    return u, n, E, it, False



# ---------- волна: модельный мост (только чтобы найти место ошибки) ----------
import scipy.sparse as sps
from scipy.sparse.linalg import eigsh

NQ = 20000
xq = np.linspace(np.log(1e-10), np.log(300.0), NQ)
rq = np.exp(xq)
hq = xq[1] - xq[0]
OFF = sps.diags([-0.5 / hq ** 2 * np.ones(NQ - 1)] * 2, [-1, 1], format='csc')
Bq = sps.diags(rq ** 2, 0, format='csc')


def wave_try(Vq, k, l, guess):
    d = 1 / hq ** 2 + (l + 0.5) ** 2 / 2 + rq ** 2 * Vq
    A = (OFF + sps.diags(d, 0)).tocsc()
    want = k - l - 1
    for kk in (1, 3, 6):
        vals, vecs = eigsh(A, k=kk, M=Bq, sigma=guess, which='LM')
        for j in np.argsort(vals):
            ph = vecs[:, j]
            big = np.abs(ph) > 1e-7 * np.abs(ph).max()
            sg = np.sign(ph[big])
            if int(np.sum(sg[1:] != sg[:-1])) == want:
                w = rq ** 2 * ph ** 2
                return vals[j], w / w.sum()
    return None


def to_r(fq, far):
    out = np.interp(lr, xq, fq)
    return np.where(r > rq[-1], far, out)


def wave(Vq, k, l, guess=None):
    if guess is not None:
        res = wave_try(Vq, k, l, guess)
        if res is not None:
            return res
    g = level(to_r(Vq, Vq[-1] * rq[-1] / r), k, l, 'Ш2')  # оценка по замыканию — только как начальная точка
    res = wave_try(Vq, k, l, g * 1.001)
    if res is None:
        raise RuntimeError(f'волна: нет места {k}{letters[l]}')
    return res


def u_wave(w):
    cw = np.cumsum(w)
    cwr = np.cumsum(w / rq)
    return cw / rq + (cwr[-1] - cwr)


def scf_wave(Z, core):
    n = {s: 2 * (2 * s[1] + 1) for s in core}
    u = {s: np.zeros_like(rq) for s in core}
    E = {s: -Z * Z / (2 * s[0] ** 2) for s in core}
    W = {}
    for it in range(600):
        newu, dE = {}, 0.0
        for s in core:
            V = -Z / rq + sum((n[t] - (t == s)) * u[t] for t in core)
            e, w = wave(V, s[0], s[1], E[s] - 1e-3 * abs(E[s]))
            dE = max(dE, abs(e - E[s]) / abs(e))
            E[s], W[s] = e, w
            newu[s] = u_wave(w)
        mix = 1.0 if it == 0 else 0.2
        u = {s: mix * newu[s] + (1 - mix) * u[s] for s in core}
        if it > 0 and dE < 1e-8:
            return u, n, E, W, it, True
    return u, n, E, W, it, False


def inside_loop(V, E, l, var, radii):
    """доля заряда одной петли внутри радиусов (по времени на петле)"""
    M, _ = Mg(l, var)
    xs, ws = [], []
    for a, b in action(E, V, M)[1]:
        x, p = on_loop(E, V, M, a, b)
        xs.append(x)
        ws.append(sth / p * (b - a) / 2)
    x, w = np.concatenate(xs), np.concatenate(ws)
    w = w / w.sum()
    return [w[x < R0].sum() for R0 in radii]


# ---------- счёт ----------
Vh = -1 / r
for var in ('Ш2', 'Ш3', 'Ш4'):
    print('проверка водорода, замыкание', var, ', '.join(f'{k}{letters[l]} {level(Vh, k, l, var):.6f}' for k, l in ((1, 0), (2, 1), (3, 2), (4, 3))))
for Zt in (1, 58):
    out = []
    for k, l in ((1, 0), (2, 1), (3, 2), (4, 3), (6, 0)):
        ex = -Zt * Zt / (2 * k * k)
        out.append(f'{k}{letters[l]} {abs(wave(-Zt / rq, k, l, ex * 1.01)[0] / ex - 1):.1e}')
    print(f'проверка водорода, волна, Z = {Zt} (относительная ошибка):', ', '.join(out))

qch = {'Na': 1, 'K': 1, 'Ca+': 2, 'Sc2+': 3, 'Ti3+': 4, 'Rb': 1, 'Sr+': 2, 'Y2+': 3, 'Zr3+': 4,
       'Cs': 1, 'Ba+': 2, 'La2+': 3, 'Ce3+': 4}
VARS = ('Ш2', 'Ш3', 'Ш4')
FIELDS = ('П0', 'П1', 'П2', 'П3')

# волновая внутренняя часть (одна на систему)
WQ = {}
for sys_, (Z, cname, lev, lim) in data.items():
    uq, nq, Eq, Wq, itq, convq = scf_wave(Z, cores[cname])
    WQ[sys_] = (uq, nq, Eq, Wq, itq, convq)
    print(f'  волна {sys_:5s}: итераций {itq}{"" if convq else " НЕ СОШЛОСЬ"}')

# петлевая внутренняя часть (по варианту)
CL = {}
for c in VARS:
    for sys_, (Z, cname, lev, lim) in data.items():
        CL[(c, sys_)] = scf(Z, cores[cname], c)

radii = (0.01, 0.03, 0.1, 0.3, 1.0, 3.0)
print('\nK: доля заряда одной петли S внутри радиуса r (r в радиусах Бора):', ', '.join(f'{x}' for x in radii))
Z = 19
u, n, Ec, it, conv = CL[('Ш4', 'K')]
uq, nq, Eq, Wq, itq, convq = WQ['K']
for s in [t for t in cores['Ar'] if t[1] == 0]:
    V = -Z / r + sum((n[t] - (t == s)) * u[t] for t in cores['Ar'])
    a = inside_loop(V, Ec[s], 0, 'Ш4', radii)
    b = [Wq[s][rq < R0].sum() for R0 in radii]
    print(f'  {s[0]}s по времени (Ш4): ' + ', '.join(f'{x:.3f}' for x in a))
    print(f'  {s[0]}s по волне:        ' + ', '.join(f'{x:.3f}' for x in b))


def depth(Ecm, k, q):
    return Ecm - (-HC * q * q / (2 * k * k))


print('\n=== Шаг 1. Поле: отношение глубины s ниже водородной, данные / модель (1 — точно)')
removed = {}
for c in VARS:
    print(f'\n--- {c}: момент ' + {'Ш2': 'ℓ + ½', 'Ш3': 'ℓ', 'Ш4': '√(ℓ(ℓ + 1))'}[c])
    print('  система    ' + '  '.join(f'{f:>7s}' for f in FIELDS) + '   | ионизация П0, П3 (данные)')
    sums = {f: [] for f in FIELDS}
    for sys_, (Z, cname, lev, lim) in data.items():
        u, n, Ec, it, conv = CL[(c, sys_)]
        uq = WQ[sys_][0]
        uqr = {t: to_r(uq[t], 1 / r) for t in cores[cname]}
        sk = [kl for kl in outer[cname] if kl[1] == 0][0]
        k = sk[0]
        name_s = f'{k}s'
        Ed = -lim + lev[name_s]
        rats, ips = [], {}
        for f in FIELDS:
            part = {'П0': lambda t: u[t], 'П1': lambda t: uqr[t] if t[1] == 0 else u[t],
                    'П2': lambda t: u[t] if t[1] == 0 else uqr[t], 'П3': lambda t: uqr[t]}[f]
            V = -Z / r + sum(n[t] * part(t) for t in cores[cname])
            Es = level(V, k, 0, c) * HC
            rt = depth(Ed, k, qch[sys_]) / depth(Es, k, qch[sys_])
            rats.append(rt)
            sums[f].append(rt - 1)
            if f in ('П0', 'П3'):
                Eo = [level(V, kk, ll, c) for kk, ll in outer[cname]]
                ips[f] = -min(Eo) * HC
        flag = '' if conv else ' (П0 не сошлось)'
        print(f'  {sys_:9s}' + '  '.join(f'{x:7.3f}' for x in rats) + f'   | {ips["П0"]:8.0f} {ips["П3"]:8.0f} ({lim:8.0f}){flag}')
    m0 = np.mean(sums['П0'])
    fr = {f: 1 - np.mean(sums[f]) / m0 for f in FIELDS}
    removed[c] = fr
    print('  среднее (отношение − 1): ' + ', '.join(f'{f} {np.mean(sums[f]):.3f}' for f in FIELDS))
    print('  доля убранного недобора: ' + ', '.join(f'{f} {fr[f]:.2f}' for f in ('П1', 'П2', 'П3')))
print('\n  итог шага 1:')
print('   «главное — петли S у центра» (П1 > ½ во всех трёх):', all(removed[c]['П1'] > 0.5 for c in VARS))
print('   «главное — раскладка заряда внутренних петель» (П3 > ½ во всех трёх):', all(removed[c]['П3'] > 0.5 for c in VARS))

print('\n=== Шаг 2. Момент: в поле П3 глубина по замыканию / глубина по волне (1 — точно), см⁻¹')
ok = {c: True for c in VARS}
okS = {c: True for c in VARS}
places = {c: 0 for c in VARS + ('волна',)}
ncase = 0
for sys_, (Z, cname, lev, lim) in data.items():
    uq, nq, Eq, Wq, itq, convq = WQ[sys_]
    Vq = -Z / rq + sum(nq[t] * uq[t] for t in cores[cname])
    Vr = -Z / r + sum(nq[t] * to_r(uq[t], 1 / r) for t in cores[cname])
    Ew, Ec_ = {}, {c: {} for c in VARS}
    rows = []
    for k, l in outer[cname]:
        nm = f'{k}{letters[l]}'
        g = level(Vr, k, l, 'Ш2')
        Ew[nm] = wave(Vq, k, l, g * 1.001)[0] * HC
        dw = depth(Ew[nm], k, qch[sys_])
        cells = []
        for c in VARS:
            Ec_[c][nm] = level(Vr, k, l, c) * HC
            dc = depth(Ec_[c][nm], k, qch[sys_])
            if abs(dw) > 1000:
                good = abs(dc / dw - 1) <= 0.05
                cells.append(f'{c} {dc / dw:6.3f}{"" if good else "*"}')
            else:
                good = abs(dc - dw) <= 50
                cells.append(f'{c} {dc - dw:+6.0f}см{"" if good else "*"}')
            if l == 0:
                okS[c] &= good
            else:
                ok[c] &= good
        rows.append(f'    {nm}: волна глубина {dw:9.0f}; ' + '; '.join(cells))
    low_d = min(lev, key=lambda s: lev[s])
    low = {'волна': min(Ew, key=lambda s: Ew[s])}
    for c in VARS:
        low[c] = min(Ec_[c], key=lambda s: Ec_[c][s])
    if sys_ != 'Na':
        ncase += 1
        for key in places:
            places[key] += (low[key] == low_d)
    print(f'  {sys_}: нижнее — данные {low_d}, волна {low["волна"]}, ' + ', '.join(f'{c} {low[c]}' for c in VARS) +
          f'; ионизация волной {-min(Ew.values()):.0f} ({lim:.0f})')
    print('\n'.join(rows))
print('  (* — вне 5 % или 50 см⁻¹)')
print('  итог шага 2, p, d, f совпадают с волной:', ', '.join(f'{c} {"да" if ok[c] else "нет"}' for c in VARS))
print('  для справки s:', ', '.join(f'{c} {"да" if okS[c] else "нет"}' for c in VARS))
print(f'  нижнее место против данных в П3 (из {ncase}):', ', '.join(f'{k} {v}' for k, v in places.items()))
