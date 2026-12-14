# Счёт состояний 0-+ по правилам pseudoscalar_count_rules_2026-12-14.md (коммит b208dd6).
# С1: на каждый уровень π (I = 1) части дают два изоскаляра η; избыток X = N_η - 2·N_π, по окнам и в целом.
# С2: описание без засчёта — ближайший порог пары барион–антибарион выше массы каждого η в окнах с избытком.
# Окна полуоткрытые [низ, верх) — уточнение, сделанное при написании скрипта.
import json, sys
data = json.load(open(sys.argv[1], encoding='utf-8'))
S = data['states']; B = data['baryons_MeV']
inset = {'R1': {'R1'}, 'R2': {'R1', 'R2'}, 'R3': {'R1', 'R2', 'R3'}}
WIN_PI = [(1200, 1600), (1600, 2000), (2000, 2300)]
WIN_ETA = [(1200, 1600), (1600, 2000), (2000, 2600)]
thr = sorted([('N N̄ (p p̄)', 2 * B['p']), ('N N̄ (n n̄)', 2 * B['n']), ('Λ Λ̄', 2 * B['Λ']),
              ('Σ⁺ Σ̄⁻', 2 * B['Σ+']), ('Σ⁰ Σ̄⁰', 2 * B['Σ0']), ('Σ⁻ Σ̄⁺', 2 * B['Σ-']),
              ('Ξ⁰ Ξ̄⁰', 2 * B['Ξ0']), ('Ξ⁻ Ξ̄⁺', 2 * B['Ξ-'])], key=lambda t: t[1])
print('Пороги пары барион–антибарион (¹S₀ даёт 0⁻⁺), МэВ:', '; '.join(f'{n} {m:.1f}' for n, m in thr))
def inwin(m, w): return w[0] <= m < w[1]
for R in ('R1', 'R2', 'R3'):
    st = [s for s in S if s['set'] in inset[R]]
    pis = [s for s in st if s['I'] == 1 and 1200 <= s['mass'] < 2300]
    etas = [s for s in st if s['I'] == 0 and 1200 <= s['mass'] < 2600]
    E = 2 * len(pis); X = len(etas) - E
    print(f'\n=== {R}: уровней π {len(pis)} ({", ".join(s["name"] for s in pis)}), ожидается η {E}, видно η {len(etas)}, избыток X = {X:+d}')
    for wp, we in zip(WIN_PI, WIN_ETA):
        p = [s for s in pis if inwin(s['mass'], wp)]; e = [s for s in etas if inwin(s['mass'], we)]
        x = len(e) - 2 * len(p)
        print(f'  окно η {we[0]/1000:.1f}–{we[1]/1000:.1f} ГэВ: π {len(p)} [{", ".join(s["name"] for s in p)}] → ждём {2*len(p)}; η {len(e)} [{", ".join(s["name"]+" "+str(s["mass"]) for s in e)}]; избыток {x:+d}')
        if x > 0:
            for s in e:
                up = [t for t in thr if t[1] >= s['mass']]
                if up: print(f'      С2 (не засчитывается): {s["name"]} {s["mass"]} → ближайший порог выше: {up[0][0]} {up[0][1]:.1f}, ниже порога на {up[0][1]-s["mass"]:.1f} МэВ')
print('\nСправка С2 для X(1835) (окно 1,6–2,0, избытка там нет): ниже порога p p̄ на', round(2 * B['p'] - 1834.0, 1), 'МэВ')
