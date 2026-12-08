# Порядок заполнения и периоды — правила: atom_periods_rules_2026-12-08.md (коммит d22182f)
# Энергии ионизации нейтральных атомов, эВ (NIST ASD 5.12, получено 08.12.2026), Z = 1 … 88
IE = [13.598434599702, 24.587389011, 5.391714996, 9.322699, 8.298019, 11.2602880, 14.53413, 13.618055,
      17.42282, 21.564541, 5.13907696, 7.646236, 5.985769, 8.15168, 10.486686, 10.3600167, 12.967633,
      15.7596119, 4.34066373, 6.1131549210, 6.56149, 6.828120, 6.746187, 6.76651, 7.4340380, 7.9024681,
      7.88101, 7.639878, 7.726380, 9.394197, 5.9993020, 7.899435, 9.78855, 9.752368, 11.81381, 13.9996055,
      4.1771281, 5.69486745, 6.21726, 6.634126, 6.75885, 7.09243, 7.11938, 7.36050, 7.45890, 8.336839,
      7.576234, 8.993820, 5.7863558, 7.343918, 8.608389, 9.009808, 10.451236, 12.1298437, 3.89390572743,
      5.2116646, 5.5769, 5.5386, 5.4702, 5.52475, 5.58187, 5.643722, 5.670385, 6.14980, 5.8638, 5.939061,
      6.0215, 6.1077, 6.184402, 6.254160, 5.425871, 6.825070, 7.549571, 7.86403, 7.83352, 8.43823, 8.96702,
      8.95883, 9.225554, 10.437504, 6.1082873, 7.4166799, 7.285516, 8.418070, 9.31751, 10.74850, 4.0727411,
      5.2784239]
assert len(IE) == 88

ratios = [(z + 1, IE[z] / IE[z - 1]) for z in range(1, 88)]
starts_data = [z for z, r in ratios if r < 0.5]
others = sorted(r for z, r in ratios if r >= 0.5)
print('Данные: начала периодов (падение больше чем вдвое):', starts_data)
print('   отношения у них:', [round(IE[z - 1] / IE[z - 2], 3) for z in starts_data],
      '; наименьшее у остальных:', round(others[0], 3))


def places_l(k):
    return [(k, l, 2 * (2 * l + 1)) for l in range(k)]


def places_L(k):
    return [(k, L, 4 * L if L < k else 2 * k) for L in range(1, k + 1)]


K = 9
variants = {
    'О1 по k, затем ℓ': sorted([p for k in range(1, K) for p in places_l(k)], key=lambda p: (p[0], p[1])),
    'О2 по k + ℓ, затем k': sorted([p for k in range(1, K) for p in places_l(k)], key=lambda p: (p[0] + p[1], p[0])),
    'О3 по k + ℓ, затем ℓ': sorted([p for k in range(1, K) for p in places_l(k)], key=lambda p: (p[0] + p[1], p[1])),
    'О4 по k + L, затем k': sorted([p for k in range(1, K) for p in places_L(k)], key=lambda p: (p[0] + p[1], p[0])),
}
letters = 'spdfghik'
for name, order in variants.items():
    z, kmax, starts, seq = 0, 0, [], []
    for k, x, n in order:
        if z + 1 > 88:
            break
        if k > kmax:
            starts.append(z + 1)
            kmax = k
        seq.append(f'{k}{letters[x]}' if 'ℓ' in name else f'{k}L{x}')
        z += n
    starts = [s for s in starts if s <= 88]
    lens = [b - a for a, b in zip(starts, starts[1:])]
    ok = starts[1:] == starts_data
    print(f'\n{name}: начала {starts}, длины {lens} —', 'проходит' if ok else 'не проходит')
    print('   порядок:', ' '.join(seq[:20]))
