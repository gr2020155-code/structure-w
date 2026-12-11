"""Р-225: ультраслабые карлики после учёта двойных. Правила — ufd_rules_2026-12-12.md (коммит 7a46cef)."""
import csv, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sat_count as sc

# ключ LVDB: (σ, ошибка вверх, ошибка вниз, верхний предел 95 % или None, источник)
OBJ = {
    'segue_1': (3.7, 1.4, 1.1, None, 'Simon 2011 / Martinez 2011'),
    'reticulum_2': (2.8, 0.7, 1.2, None, 'Minor 2019'),
    'willman_1': (4.7, 1.5, 1.3, None, 'Chiu 2026'),
    'bootes_1': (4.00, 0.35, 0.35, None, 'LVDB (Sandford 2026)'),
    'triangulum_2': (None, None, None, 3.4, '2108.10867'),
    'ursa_major_3': (None, None, None, 2.3, '2510.02431'),
}


def main(lv):
    rows = {r['key']: r for r in csv.DictReader(open(lv, encoding='utf-8'))}
    zs = []; above = 0; allsmall = True
    print(f"{'объект':14s} {'M_V':>6s} {'r, пк':>6s} | {'σ_obs':>16s} {'источник':26s} | {'σ_N':>5s} {'σ_E':>5s} | {'z_N':>6s} {'z_E':>6s} | {'r_E':>6s}")
    for k, (s, up, dn, ul, src) in OBJ.items():
        r = rows[k]; o = dict(MV=float(r['M_V']), Re=float(r['rhalf_sph_physical']))
        sN = sc.predict(o, 'N')[0]; sE = sc.predict(o, 'I')[0]
        if s is None:
            print(f"{k:14s} {o['MV']:6.2f} {o['Re']:6.2f} | {'< ' + format(ul, '.1f') + ' (95 %)':>16s} {src:26s} | {sN:5.2f} {sE:5.2f} | "
                  f"предел согласен с N: {'да' if sN < ul else 'нет'}, с E: {'да' if sE < ul else 'нет'}")
            continue
        zN = (s - sN) / (dn if sN < s else up); zE = (s - sE) / (dn if sE < s else up)
        zs.append(zE); above += zE >= 2; allsmall &= abs(zE) < 2
        print(f"{k:14s} {o['MV']:6.2f} {o['Re']:6.2f} | {s:5.2f} +{up:.2f}/−{dn:.2f} {src:26s} | {sN:5.2f} {sE:5.2f} | {zN:+6.1f} {zE:+6.1f} | {math.log10(s / sE):+6.2f}")
    Z = sum(zs) / math.sqrt(len(zs))
    v = 'проблема для (а)' if above >= 2 else '(а) держится' if allsmall else 'слабо'
    print(f'z_E ≥ +2: {above} из {len(zs)}; совокупно Z = Σz_E/√N = {Z:+.2f}')
    print(f'Вердикт: {v}')
    print('Сбоку (арифметика): медиана r_I тусклых спутников Р-220 +0,32 → после поправки на неучтённые двойные (σ ниже на 0,09–0,24 dex): '
          f'{0.32 - 0.24:+.2f}…{0.32 - 0.09:+.2f}')


if __name__ == '__main__':
    main(sys.argv[1])
