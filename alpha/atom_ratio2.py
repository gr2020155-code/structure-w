# Проверка замечания автора 08.12: «12270 против 25539 — разница ровно в два раза».
# Критерий (до счёта): множитель 2 — настоящий, если отношение данные/модель
# одно и то же (2 ± 0,1) во всех случаях одного вида. Смотрим два вида:
#  (а) зазор между местами d и s (и f и d) — данные/модель, со знаком;
#  (б) насколько место опустилось ниже водородного из-за захода внутрь:
#      сдвиг = E − E_H, E_H = −R q² / k², q — заряд, который видит внешний электрон.
import re, sys
R = 109737.3
q = {'Na': 1, 'K': 1, 'Ca+': 2, 'Sc2+': 3, 'Ti3+': 4, 'Rb': 1, 'Sr+': 2, 'Y2+': 3, 'Zr3+': 4,
     'Cs': 1, 'Ba+': 2, 'La2+': 3, 'Ce3+': 4}
txt = open(sys.argv[1], encoding='utf-8').read()
for block in txt.split('=== ')[1:]:
    var = block.split('\n')[0]
    print('===', var)
    for line in block.split('\n')[1:]:
        mm = re.match(r'\s+(\S+)\s+итераций.*ионизация\s+(\d+) \(\s*(\d+)\); над нижним: (.*)', line)
        if not mm:
            continue
        name, ipm, ipd, rest = mm.group(1), int(mm.group(2)), int(mm.group(3)), mm.group(4)
        lv = {}
        for s, a, b in re.findall(r'(\d[spdf])\s+(\d+) \(\s*(\d+)\)', rest):
            lv[s] = (-ipm + int(a), -ipd + int(b))
        out = []
        # (б) сдвиг ниже водородного
        for s, (em, ed) in lv.items():
            k = int(s[0]); eh = -R * q[name] ** 2 / k ** 2
            sm, sd = em - eh, ed - eh
            out.append(f'{s} сдвиг м {sm:8.0f} д {sd:8.0f} отн {sd / sm if abs(sm) > 1 else float("nan"):5.2f}')
        # (а) зазор d − s (у [Ar], [Kr], [Xe]) и f − d
        gaps = []
        ss = [s for s in lv if s[1] == 's']; ds = [s for s in lv if s[1] == 'd']; fs = [s for s in lv if s[1] == 'f']
        if ss and ds:
            s, d = ss[0], ds[0]
            gm, gd = lv[d][0] - lv[s][0], lv[d][1] - lv[s][1]
            gaps.append(f'{d}−{s}: м {gm:7d} д {gd:7d} отн {gd / gm:6.2f}')
        if ds and fs and q[name] >= 3:
            d, f = ds[0], fs[0]
            gm, gd = lv[f][0] - lv[d][0], lv[f][1] - lv[d][1]
            gaps.append(f'{f}−{d}: м {gm:7d} д {gd:7d} отн {gd / gm:6.2f}')
        print(f'  {name:5} ' + ' | '.join(gaps))
        print('        ' + ' ; '.join(out))
