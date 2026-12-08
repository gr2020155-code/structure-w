# Глубина мест в атоме со многими электронами и порядок заполнения
# Правила: atom_fill_rules_2026-12-08.md (коммит ab27465). Атомные единицы (a₀, хартри).
import numpy as np
from scipy.integrate import solve_ivp

# --- функция Томаса — Ферми: φ'' = φ^(3/2)/√x, φ(0) = 1, φ(∞) = 0
B = -1.588071022611375
x0 = 1e-6
y0 = [1 + B * x0 + 4 / 3 * x0 ** 1.5, B + 2 * x0 ** 0.5]


def rhs(x, y):
    p = max(y[0], 0.0)
    return [y[1], p ** 1.5 / np.sqrt(x)]


def stop(x, y):
    return y[1]  # производная стала положительной — стрельба ушла
stop.terminal = True
sol = solve_ivp(rhs, (x0, 60), y0, method='DOP853', rtol=1e-12, atol=1e-14, events=stop, dense_output=True)
xs = np.linspace(x0, sol.t[-1], 200000)
ph = sol.sol(xs)[0]
good = (ph > 0) & (np.gradient(ph, xs) < 0)
xmax = xs[np.argmin(good)] if not good.all() else xs[-1]
# надёжный участок — до заметного ухода; дальше хвост −1/r всё равно главнее при Z ≤ 88
xmax = min(xmax, 25.0)
print(f'φ(1) = {sol.sol(1.0)[0]:.6f} (табл. 0,424008), φ(10) = {sol.sol(10.0)[0]:.6f} (табл. 0,024314), '
      f'надёжно до x = {xmax:.1f}, φ там = {sol.sol(xmax)[0]:.5f}')

r = np.logspace(-7, np.log10(800), 24000)


def potential(Z):
    b = 0.88534 * Z ** (-1 / 3)
    x = r / b
    phi = np.where(x <= xmax, sol.sol(np.minimum(x, xmax))[0], 0.0)
    return -np.maximum(Z * phi, 1.0) / r


def action(E, V, M, Z):
    Q = 2 * (E - V) - (M * M) / (r * r)
    pos = Q > 0
    if not pos.any():
        return 0.0
    s = np.sqrt(np.where(pos, Q, 0.0))
    idx = np.flatnonzero(np.diff(np.concatenate(([0], pos.astype(int), [0]))))
    best = 0.0
    for i, j in zip(idx[0::2], idx[1::2]):  # отрезок [i, j-1]
        rr, ss = r[i:j], s[i:j]
        val = np.trapezoid(ss, rr) if j - i > 1 else 0.0
        if i > 0:  # левая точка поворота
            a = r[i - 1] + (r[i] - r[i - 1]) * (0 - Q[i - 1]) / (Q[i] - Q[i - 1])
            val += 2 / 3 * (r[i] - a) * s[i]
        elif M == 0:
            val += 2 * np.sqrt(2 * Z * r[0])
        if j < len(r):
            bb = r[j - 1] + (r[j] - r[j - 1]) * (0 - Q[j - 1]) / (Q[j] - Q[j - 1])
            val += 2 / 3 * (bb - r[j - 1]) * s[j - 1]
        best = max(best, val)
    return best


def level(Z, V, k, l, c):
    M = l + c
    target = np.pi * (k - l - 1 + 1 - c)
    lo = np.min(V + M * M / (2 * r * r)) + 1e-12
    hi = -1e-7
    if action(hi, V, M, Z) < target:
        return None
    for _ in range(48):
        mid = 0.5 * (lo + hi)
        if action(mid, V, M, Z) < target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


states = [(k, l) for k in range(1, 8) for l in range(min(k, 4))]
letters = 'spdf'
data_starts = [3, 11, 19, 37, 55, 87]
data_first = {1: 5, 2: 21, 3: 58}
data_delta = {11: {(3, 0): 1.373, (3, 1): 0.883, (3, 2): 0.010}, 19: {(4, 0): 2.230, (4, 1): 1.767, (3, 2): 0.146}}

V1 = potential(1)
for c in (1, 0.5, 0):
    print(f'проверка водорода, c = {c}: 1s = {level(1, V1, 1, 0, c):.6f}, 2p = {level(1, V1, 2, 1, c):.6f}, '
          f'3d = {level(1, V1, 3, 2, c):.6f} (точно −0,5; −0,125; −0,055556)')

for name, c in (('Ш1 (c = 1)', 1.0), ('Ш2 (c = ½)', 0.5), ('Ш3 (c = 0)', 0.0)):
    print(f'\n=== {name}')
    kmax_prev, starts, first, last = 0, [], {}, {}
    for Z in range(1, 89):
        V = potential(Z)
        E = {(k, l): level(Z, V, k, l, c) for k, l in states}
        order = sorted([s for s in states if E[s] is not None], key=lambda s: E[s])
        n, occ = 0, []
        for s in order:
            if n >= Z:
                break
            occ.append(s)
            n += 2 * (2 * s[1] + 1)
        km = max(s[0] for s in occ)
        if km > kmax_prev:
            starts.append(Z)
        kmax_prev = km
        for s in occ:
            first.setdefault(s[1], Z)
        last[Z] = f'{occ[-1][0]}{letters[occ[-1][1]]}'
        if Z in data_delta:
            dd = ', '.join(f'{k}{letters[l]} {k - 1 / np.sqrt(-2 * E[(k, l)]):.3f} (данные {v})' for (k, l), v in data_delta[Z].items())
            print(f'  Z = {Z} квантовые дефекты: {dd}')
    ok = starts[1:] == data_starts
    print(f'  начала периодов: {starts[1:]} (данные {data_starts}) —', 'проходит' if ok else 'не проходит')
    print('  первые p, d, f: ' + ', '.join(f'{letters[l]} Z = {first.get(l)} (данные {v})' for l, v in data_first.items()))
    print('  последнее занятое место: ' + ', '.join(f'{Z}:{last[Z]}' for Z in (5, 11, 19, 20, 21, 29, 31, 37, 39, 49, 55, 57, 58, 71, 81, 87)))
