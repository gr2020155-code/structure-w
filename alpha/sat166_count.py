"""Р-226: А-166 на шаровых скоплениях. Правила — sat166_rules_2026-12-12.md (коммит 151a3ca)."""
import math, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gc_count as gc
import sat_count as sc

A0 = gc.ASTAR / 6
L10 = math.log(10)


def extra(ct):
    out = {}
    for l in open(ct, encoding='utf-8'):
        if l.startswith('#') or not l.strip():
            continue
        t = l.split()
        if len(t) not in (34, 37):
            continue
        v = [float(x) for x in t[1:34]]
        out[t[0].replace('_', ' ')] = dict(rho_c=v[18], rho_hm=v[19], lgTrh=v[22], lgMini=v[23], rhm=v[16])
    return out


def rank(a):
    o = np.argsort(a, kind='mergesort'); r = np.empty(len(a)); r[o] = np.arange(len(a))
    # средние ранги для равных
    vals, inv, cnt = np.unique(a, return_inverse=True, return_counts=True)
    s = np.zeros(len(vals)); np.add.at(s, inv, r)
    return (s / cnt)[inv]


def spearman(x, y):
    rx, ry = rank(np.asarray(x)), rank(np.asarray(y))
    return float(np.corrcoef(rx, ry)[0, 1])


def perm(x, y, n=20000, seed=7):
    rho = spearman(x, y); rng = np.random.default_rng(seed); y = np.asarray(y)
    sims = np.array([spearman(x, rng.permutation(y)) for _ in range(n)])
    return rho, float(np.mean(sims <= rho)), float(np.mean(sims >= rho))


def slope(x, y, e, nb=2000, seed=3):
    x, y, w = np.asarray(x), np.asarray(y), 1 / (np.asarray(e) ** 2 + 0.05 ** 2)
    def fit(i):
        A = np.vstack([np.ones(len(i)), x[i]]).T * np.sqrt(w[i])[:, None]
        return np.linalg.lstsq(A, y[i] * np.sqrt(w[i]), rcond=None)[0][1]
    b = fit(np.arange(len(x))); rng = np.random.default_rng(seed)
    bs = np.array([fit(rng.integers(0, len(x), len(x))) for _ in range(nb)])
    return b, float(np.std(bs))


def main(ct, rv, lv):
    comb, _ = gc.read_combined(ct); prof, _ = gc.read_rv(rv); objs, _ = gc.build(comb, prof); ex = extra(ct)
    G = []
    for o in objs:
        sN, aN = gc.predict(o, 'N')
        if aN >= A0 or 20 <= o['R'] <= 30:
            continue
        m = 'C' if o['R'] < 20 else 'E'
        sm = gc.predict(o, m)[0]
        lev = math.log10(sm / sN)
        if lev < 0.10:
            continue
        el = o['es'] / (o['s'] * L10)
        f = (math.log10(o['s']) - math.log10(sN)) / lev
        x = ex[o['name']]
        L = o['L']; r12 = 4 / 3 * o['rh']
        G.append(dict(name=o['name'], R=o['R'], m=m, lev=lev, f=f, ef=el / lev, P1=x['rho_c'], P2=x['rho_hm'], P3=-x['lgTrh'],
                      P4=x['lgMini'] - 3 * math.log10(x['rhm']), rho12=math.log10(3 * (L / 2) / (4 * math.pi * r12 ** 3))))
    print(f'Шаровых с запасом ≥ 0,10: {len(G)} (внутри {sum(g["m"] == "C" for g in G)}, снаружи {sum(g["m"] == "E" for g in G)})')
    print(f"{'имя':14s} {'R':>6s} {'m':>2s} {'запас':>6s} {'f':>6s} {'e_f':>5s} | {'П1 ρc':>6s} {'П2 ρhm':>6s} {'П3':>6s} {'П4':>6s} {'ρ½':>6s}")
    for g in sorted(G, key=lambda g: g['P1']):
        print(f"{g['name'][:14]:14s} {g['R']:6.1f} {g['m']:>2s} {g['lev']:6.2f} {g['f']:+6.2f} {g['ef']:5.2f} | {g['P1']:6.2f} {g['P2']:6.2f} {g['P3']:6.2f} {g['P4']:6.2f} {g['rho12']:6.2f}")
    res = {}
    for key, nm in (('P1', 'П1 центральная плотность'), ('P2', 'П2 плотность внутри rh,m'), ('P3', 'П3 −lg T_rh'), ('P4', 'П4 начальная плотность (мост)')):
        for sub, title in ((G, 'все'), ([g for g in G if g['m'] == 'E'], 'снаружи')):
            if len(sub) < 4:
                print(f'{nm}, {title}: мало ({len(sub)})'); continue
            rho, pneg, ppos = perm([g[key] for g in sub], [g['f'] for g in sub])
            b, eb = slope([g[key] for g in sub], [g['f'] for g in sub], [g['ef'] for g in sub])
            print(f'{nm}, {title} (N={len(sub)}): ρ = {rho:+.3f}, p(≤) = {pneg:.4f}, p(≥) = {ppos:.4f}; наклон {b:+.3f} ± {eb:.3f}')
            res[(key, title)] = (rho, pneg, ppos)
    rho, pneg, ppos = res[('P1', 'все')]
    v = 'поддерживает А-166' if rho <= -0.3 and pneg <= 0.05 else 'против' if rho >= 0.3 and ppos <= 0.05 else 'не различить'
    print(f'Вердикт по П1: {v}')

    dw, _ = sc.load(lv)
    D = []
    for o in dw['sat'] + dw['field']:
        sN, _, aN, L = sc.predict(o, 'N'); sI = sc.predict(o, 'I')[0]
        lev = math.log10(sI / sN)
        if aN >= A0 or lev < 0.10:
            continue
        r12 = 4 / 3 * o['Re']
        D.append(dict(f=(math.log10(o['s']) - math.log10(sN)) / lev, rho12=math.log10(3 * (L / 2) / (4 * math.pi * r12 ** 3))))
    allx = [g['rho12'] for g in G] + [d['rho12'] for d in D]; ally = [g['f'] for g in G] + [d['f'] for d in D]
    rho, pneg, ppos = perm(allx, ally)
    print(f'(ii) между классами: карликов {len(D)}, шаровых {len(G)}; ρ(f, ρ½) = {rho:+.3f}, p(≤) = {pneg:.4f}')
    print(f'    медианы: карлики f {np.median([d["f"] for d in D]):+.2f}, lg ρ½ {np.median([d["rho12"] for d in D]):+.2f}; '
          f'шаровые f {np.median([g["f"] for g in G]):+.2f}, lg ρ½ {np.median([g["rho12"] for g in G]):+.2f}')
    print(f'    наибольшая lg ρ½ у карликов {max(d["rho12"] for d in D):+.2f}, наименьшая у шаровых {min(g["rho12"] for g in G):+.2f}')
    UFD = {'segue_1': 3.7, 'reticulum_2': 2.8, 'willman_1': 4.7, 'bootes_1': 4.0}
    import csv
    rows = {r['key']: r for r in csv.DictReader(open(lv, encoding='utf-8'))}
    print('(iii) ультраслабые (Д-135):')
    for k, s in UFD.items():
        o = dict(MV=float(rows[k]['M_V']), Re=float(rows[k]['rhalf_sph_physical']))
        sN, _, aN, L = sc.predict(o, 'N'); sI = sc.predict(o, 'I')[0]
        r12 = 4 / 3 * o['Re']
        print(f'    {k:12s} f {(math.log10(s) - math.log10(sN)) / math.log10(sI / sN):+.2f}  lg ρ½ {math.log10(3 * (L / 2) / (4 * math.pi * r12 ** 3)):+.2f}')


if __name__ == '__main__':
    main(*sys.argv[1:4])
