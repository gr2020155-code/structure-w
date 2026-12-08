# Что задаёт глубину петли (L или ℓ) и как часто петля S у протона
# Правила: atom_depth_rules_2026-12-08.md (коммит 599257a)
import math

Rinf = 109737.31568  # см⁻¹
me_u = 0.000548579909065
atoms = {
    'Na': (22.98977, 41449.451, [  # (k, ℓ, J, E см⁻¹) — нижний k каждого вида и следующий
        (3, 0, 0.5, 0.0), (4, 0, 0.5, 25739.999),
        (3, 1, 0.5, 16956.17025), (3, 1, 1.5, 16973.36619), (4, 1, 0.5, 30266.99), (4, 1, 1.5, 30272.58),
        (3, 2, 2.5, 29172.837), (3, 2, 1.5, 29172.887), (4, 2, 2.5, 34548.729), (4, 2, 1.5, 34548.764),
        (4, 3, 3.5, 34586.92), (4, 3, 2.5, 34586.92)]),
    'K': (38.96371, 35009.8140, [
        (4, 0, 0.5, 0.0), (5, 0, 0.5, 21026.551),
        (4, 1, 0.5, 12985.185724), (4, 1, 1.5, 13042.896027),
        (3, 2, 2.5, 21534.680), (3, 2, 1.5, 21536.988), (4, 2, 2.5, 27397.077), (4, 2, 1.5, 27398.147),
        (4, 3, 2.5, 28127.85), (4, 3, 3.5, 28127.85)]),
}
letters = 'spdf'
print('Вопрос 1: квантовый дефект δ = k − n*')
verdict = {'Г1': True, 'Г2': True}
for atom, (M, lim, lev) in atoms.items():
    R = Rinf / (1 + me_u / M)
    rows = []
    for k, l, J, E in lev:
        ns = math.sqrt(R / (lim - E))
        L = int(J + 0.5)
        rows.append((k, l, J, L, k - ns))
        print(f'  {atom} {k}{letters[l]}{J:.1f}: L = {L}, δ = {k - ns:.4f}')
    kmin = {}
    for k, l, J, L, d in rows:
        kmin[l] = min(kmin.get(l, 99), k)
    low = [r for r in rows if r[0] == kmin[r[1]]]
    for var, key in (('Г1', lambda r: r[3]), ('Г2', lambda r: r[1])):
        groups = {}
        for r in low:
            groups.setdefault(key(r), []).append(r[4])
        spreads = {g: max(v) - min(v) for g, v in groups.items()}
        ok = all(s < 0.05 for s in spreads.values())
        verdict[var] &= ok
        name = 'L' if var == 'Г1' else 'ℓ'
        print(f'  {atom} {var} (группы по {name}, нижний k): разброс',
              {f'{name}={g}': round(s, 4) for g, s in sorted(spreads.items())}, '—', 'да' if ok else 'нет')
for var, ok in verdict.items():
    print(f'{var}:', 'проходит' if ok else 'не проходит')

h1, h2, e2 = 1420405751.768, 177556834.3, 6.7
r = h1 / h2
print(f'\nВопрос 2: сверхтонкое 1S/2S = {r:.6f} (±{r * e2 / h2:.1e})')
for var, pred in (('В1 раз за переход (k³)', 8), ('В2 раз за такт восьмёрки', 1), ('В3 раз за отстающий цикл (k²)', 4)):
    dev = (r - pred) / pred
    print(f'  {var}: {pred}, отклонение {dev * 100:+.4f} % —', 'проходит' if abs(dev) < 0.001 else 'не проходит')
