# Итог по правилам atom_exchange_rules_2026-12-08.md из двух выводов atom_exchange.py:
# прогон 1 (11 систем, остановился на La²⁺) и прогон 2 (La²⁺, Ce³⁺ после исправления поиска места).
import re, sys
import numpy as np

blocks = {}
for fn in sys.argv[1:]:
    txt = open(fn, encoding='utf-8').read()
    for m in re.finditer(r'\n  (\S+): итераций без обмена (\d+)([^;]*), с обменом (\d+)([^;]*); данные: нижнее (\S+), предел (\d+)\n'
                         r'(.*?)(?=\n\n|\nTraceback|\n  среднее|\Z)', txt, re.S):
        name, low_d, body = m.group(1), m.group(6), m.group(8)
        conv = 'НЕ СОШЛОСЬ' not in (m.group(3) + m.group(5))
        res = {}
        for key, low, depth in re.findall(r'(без|с)\s+обмена: нижнее (\S+);.*?\n\s+глубина данные / модель: (.*)', body):
            s_rat = float(re.search(r'\d[s] (\d+\.\d+)', depth).group(1))
            res[key] = (low, s_rat)
        if len(res) == 2:
            blocks[name] = (low_d, res, conv)

order = ['Na', 'K', 'Ca+', 'Sc2+', 'Ti3+', 'Rb', 'Sr+', 'Y2+', 'Zr3+', 'Cs', 'Ba+', 'La2+', 'Ce3+']
missing = [s for s in order if s not in blocks]
print('систем найдено:', len(blocks), '; нет:', missing or '—')
rat = {'без': [], 'с': []}
match = {'без': 0, 'с': 0}
miss = {'без': [], 'с': []}
for s in order:
    if s not in blocks:
        continue
    low_d, res, conv = blocks[s]
    line = f'  {s:5s} данные {low_d:3s}'
    for key in ('без', 'с'):
        low, r = res[key]
        rat[key].append(r - 1)
        line += f' | {key} обмена: {low:3s} s {r:.3f}'
        if s != 'Na':
            match[key] += (low == low_d)
            if low != low_d:
                miss[key].append(s)
    print(line + ('' if conv else '  (не сошлось)'))
m0, m1 = np.mean(rat['без']), np.mean(rat['с'])
n = len([s for s in order if s in blocks and s != 'Na'])
print(f'\nсреднее (отношение глубины s − 1): без обмена {m0:.3f}, с обменом {m1:.3f}; доля убранного недобора {1 - m1 / m0:.2f}')
print(f'«обмен закрывает недобор s» (доля > ½): {"да" if 1 - m1 / m0 > 0.5 else "нет"}')
verdict = 'ставит на место' if match['с'] == n else ('почти' if match['с'] == n - 1 else 'нет')
print(f'нижнее место против данных (из {n}): без обмена {match["без"]} (промахи: {", ".join(miss["без"]) or "—"}), '
      f'с обменом {match["с"]} (промахи: {", ".join(miss["с"]) or "—"}) — {verdict}')
