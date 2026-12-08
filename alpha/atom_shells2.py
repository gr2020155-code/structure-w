# Поле оболочек, вариант Ш4: момент петли по длине √(ℓ(ℓ + 1)) (В-510)
# Правила: atom_shells2_rules_2026-12-08.md (коммит 366ae7e); остальное — как atom_shells.py
# Правила: atom_shells_rules_2026-12-08.md (коммит df5d106). Атомные единицы (a₀, хартри).
# Прогон 1 не сошёлся (раскачка с периодом 2 при подмешивании 0,5) — atom_shells_output_run1_not_converged.txt;
# исправлен только метод счёта: подмешивание 0,1 (до 600 повторов, порог — относительное изменение уровней 10⁻⁸);
# дно ямы круговой петли уточняется параболой (иначе радиус прыгает по точкам сетки).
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
    best, reg = 0.0, None
    for a, b in regions(E, V, M):
        x, p = on_loop(E, V, M, a, b)
        val = np.sum(p * sth) * (b - a) / 2 * np.pi / NT
        if val > best:
            best, reg = val, (a, b)
    return best, reg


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


def level(V, k, l, c):
    M = np.sqrt(l * (l + 1))  # длина момента (В-510)
    target = np.pi * (k - l - 1 + (l + 1 - np.sqrt(l * (l + 1))))  # γ_ℓ: точный водород
    lo = np.min(V + M * M / (2 * r * r)) + 1e-12
    if target <= 0:  # n_r + 1 − c = 0: круговая петля, энергия — дно ямы
        return circ(V, M)[1]
    hi = -1e-9
    if action(hi, V, M)[0] < target:
        return None
    return brentq(lambda E: action(E, V, M)[0] - target, lo, hi, xtol=1e-11, rtol=1e-13, maxiter=200)


def u_of(V, E, l, c):
    """потенциал одного электрона петли (заряд по времени на петле, по слоям)"""
    M = np.sqrt(l * (l + 1))  # длина момента (В-510)
    _, reg = action(E, V, M)
    if reg is None:  # круговая петля: весь заряд на одном радиусе
        x, w = np.array([circ(V, M)[0]]), np.array([1.0])
    else:
        x, p = on_loop(E, V, M, *reg)
        w = sth / p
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


Vh = -1 / r
print('проверка водорода:', ', '.join(f'{k}{letters[l]} {level(Vh, k, l, None):.6f} (точно {-0.5 / k ** 2:.6f})' for k, l in ((1, 0), (2, 1), (3, 2), (4, 3), (5, 2))))
for name, c in (('Ш4 (M = √(ℓ(ℓ + 1)))', None),):
    print(f'\n=== {name}')
    match, cases, bad = 0, 0, 0
    cache = {}
    for sys_, (Z, cname, lev, lim) in data.items():
        u, n, Ec, it, conv = scf(Z, cores[cname], c)
        Vout = -Z / r + sum(n[t] * u[t] for t in cores[cname])
        Eo = {f'{k}{letters[l]}': level(Vout, k, l, c) for k, l in outer[cname]}
        low_m = min(Eo, key=lambda s: Eo[s])
        low_d = min(lev, key=lambda s: lev[s])
        rel = ', '.join(f'{s} {(Eo[s] - Eo[low_m]) * HC:8.0f} ({lev[s] - lev[low_d]:8.0f})' for s in lev)
        ie = -Eo[low_m] * HC
        line = f'  {sys_:5s} итераций {it:3d}{"" if conv else " НЕ СОШЛОСЬ"}; нижнее: модель {low_m}, данные {low_d}; ' \
               f'ионизация {ie:8.0f} ({lim:8.0f}); над нижним: {rel}'
        print(line)
        if sys_ == 'Na' or sys_ == 'K':
            dd = ', '.join(f'{s} δ = {int(s[0]) - 1 / np.sqrt(-2 * Eo[s]):.3f}' for s in lev)
            print(f'        квантовые дефекты: {dd}')
        if sys_ != 'Na':
            cases += 1
            match += (low_m == low_d)
            bad += (not conv)
        elif not conv:
            bad += 1
    verdict = 'не определено (есть несошедшиеся)' if bad else ('проходит' if match == cases else 'не проходит')
    print(f'  нижнее место совпало в {match} из {cases}; не сошлось {bad} —', verdict)
