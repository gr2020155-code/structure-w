"""Р-224: шесть далёких скоплений по опубликованным работам. Правила — gcl_rules_2026-12-11.md (коммит a265b25)."""
import math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gc_count as gc

# σ, ошибка вверх, ошибка вниз, источник
LIT = {
    'Pal 4': [(0.87, 0.18, 0.18, 'Frank 2012')],
    'Pal 14': [(0.38, 0.12, 0.12, 'Jordi 2009'), (0.71, 0.16, 0.16, 'Baumgardt, Д-133')],
    'Pal 3': [(1.70, 0.34, 0.34, 'Baumgardt, Д-133 (статьи нет)')],
    'Pyxis': [(1.06, 0.14, 0.14, 'Baumgardt, Д-133 (статьи нет)')],
    'Crater': [(2.04, 2.19, 1.06, 'Voggel 2016')],
    'Sgr 2': [(1.7, 0.5, 0.5, 'Longeard 2021')],
}


def z(obs, up, dn, pred):
    return (obs - pred) / (dn if pred < obs else up)


def cls(zN, zE):
    aN, aE = abs(zN), abs(zE)
    if aN < 2 and aE >= 3: return 'как N'
    if aE < 2 and aN >= 3: return 'как E'
    if aN < 2 and 2 <= aE < 3: return 'склоняется к N'
    if aE < 2 and 2 <= aN < 3: return 'склоняется к E'
    return 'не различить'


def main(ct):
    comb, _ = gc.read_combined(ct)
    objs = {k: dict(name=k, R=c['R'], L=c['mass'] / c['ml'], rh=c['rh']) for k, c in comb.items() if k in LIT}
    Lsgr = 10 ** (-0.4 * (-5.21 - 4.83))
    objs['Sgr 2'] = dict(name='Sgr 2', R=57.04, L=Lsgr, rh=33.88)
    res = []
    print(f"{'объект':8s} {'R_GC':>6s} {'logL':>5s} {'rh':>5s} | {'σ_obs':>16s} {'источник':30s} | {'σ_N':>5s} {'σ_E':>5s} {'σ_C':>5s} | {'z_N':>6s} {'z_E':>6s} {'z_C':>6s} | отнесение")
    for k in ('Pal 4', 'Pal 14', 'Pal 3', 'Pyxis', 'Crater', 'Sgr 2'):
        o = objs[k]
        sN, sE, sC = gc.predict(o, 'N')[0], gc.predict(o, 'E')[0], gc.predict(o, 'C')[0]
        for i, (s, up, dn, src) in enumerate(LIT[k]):
            zN, zE, zC = z(s, up, dn, sN), z(s, up, dn, sE), z(s, up, dn, sC)
            c = cls(zN, zE)
            if i == 0:
                res.append(c)
            print(f"{k:8s} {o['R']:6.1f} {math.log10(o['L']):5.2f} {o['rh']:5.1f} | {s:5.2f} +{up:.2f}/−{dn:.2f} {src:30s} | {sN:5.2f} {sE:5.2f} {sC:5.2f} | {zN:+6.1f} {zE:+6.1f} {zC:+6.1f} | {c}{'' if i == 0 else ' (вариант)'}")
        if k == 'Pal 4':
            ups = 29800 / o['L']
            sN2 = gc.predict(o, 'N', ups=ups)[0]; sE2 = gc.predict(o, 'E', ups=ups)[0]
            s, up, dn, _ = LIT[k][0]
            print(f"   вариант N₂: Υ = {ups:.2f} (масса Frank 29 800): σ_N {sN2:.2f}, σ_E {sE2:.2f}, z_N {z(s, up, dn, sN2):+.1f}, z_E {z(s, up, dn, sE2):+.1f}")
    nN = sum(r == 'как N' for r in res); nE = sum(r == 'как E' for r in res)
    v = 'отвергнут' if nN >= 2 and nE == 0 else 'держится' if nE >= 2 and nN == 0 else 'смешано'
    print(f'Отнесения (основные значения): {res}')
    print(f'Итог по закону E для шести далёких скоплений: {v}')


if __name__ == '__main__':
    main(sys.argv[1])
