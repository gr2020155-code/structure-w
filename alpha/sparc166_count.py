"""Р-227: А-166 на дисках SPARC. Правила — sparc166_rules_2026-12-12.md (коммит 574f1aa).
python -P -E -X utf8 sparc166_count.py <папка sparc_data>"""
import math, sys
import numpy as np

KPC = 3.0857e19; KMS = 1e3; L10 = math.log(10)
d = sys.argv[1]


def data_lines(path):
    L = open(path, encoding='ascii').read().splitlines()
    last = max(i for i, s in enumerate(L) if s.startswith('-----'))
    return [s for s in L[last + 1:] if s.strip()]


T1 = {}
for s in data_lines(f'{d}/SPARC_Lelli2016c.mrt'):
    t = s.split(); assert len(t) == 19, s
    T1[t[0]] = dict(T=int(t[1]), Inc=float(t[5]), L=float(t[7]), SBeff=float(t[10]), SBdisk=float(t[12]), MHI=float(t[13]), Q=int(t[17]))
rows = []
for s in data_lines(f'{d}/MassModels_Lelli2016c.mrt'):
    t = s.split(); assert len(t) == 10, s
    rows.append((t[0],) + tuple(float(x) for x in t[1:8]))


def lawE(gb, a0):
    # a(1 − e^{−a/a0}) = gb, решение итерацией по корню (монотонно)
    lo = gb.copy(); hi = gb / (-np.expm1(-gb / a0)) + gb
    for _ in range(80):
        mid = np.sqrt(lo * hi)
        f = mid * (-np.expm1(-mid / a0)) - gb
        hi = np.where(f > 0, mid, hi); lo = np.where(f > 0, lo, mid)
    return np.sqrt(lo * hi)


def galaxy_points(UD, UB):
    G = {}
    for g, D, R, V, eV, Vg, Vd, Vb in rows:
        if not (T1[g]['Q'] <= 2 and T1[g]['Inc'] >= 30.0) or V <= 0 or R <= 0 or eV / V >= 0.1:
            continue
        gobs = (V * KMS) ** 2 / (R * KPC)
        gbar = (Vg * abs(Vg) + UD * Vd * abs(Vd) + UB * Vb * abs(Vb)) * KMS ** 2 / (R * KPC)
        if gbar <= 0:
            continue
        e = math.sqrt((2 * eV / (V * L10)) ** 2 + 0.05 ** 2)
        G.setdefault(g, []).append((gobs, gbar, e))
    return G


GRID = np.arange(-12.0, -8.5 + 1e-9, 0.005)


def fit_a0(pts):
    go = np.array([p[0] for p in pts]); gb = np.array([p[1] for p in pts]); e = np.array([p[2] for p in pts])
    chi = np.array([np.sum(((np.log10(go) - np.log10(lawE(gb, 10 ** la))) / e) ** 2) for la in GRID])
    i = int(np.argmin(chi))
    if i == 0 or i == len(GRID) - 1:
        return None
    red = max(1.0, chi[i] / max(1, len(go) - 1))
    ok = GRID[chi <= chi[i] + red]
    return GRID[i], 0.5 * (ok.max() - ok.min()), chi[i] / max(1, len(go) - 1)


def rank(a):
    a = np.asarray(a); o = np.argsort(a, kind='mergesort'); r = np.empty(len(a)); r[o] = np.arange(len(a))
    vals, inv, cnt = np.unique(a, return_inverse=True, return_counts=True)
    s = np.zeros(len(vals)); np.add.at(s, inv, r)
    return (s / cnt)[inv]


def spearman(x, y):
    return float(np.corrcoef(rank(x), rank(y))[0, 1])


def perm(x, y, n=20000, seed=11):
    rho = spearman(x, y); rng = np.random.default_rng(seed); y = np.asarray(y)
    sims = np.array([spearman(x, rng.permutation(y)) for _ in range(n)])
    return rho, float(np.mean(sims <= rho)), float(np.mean(sims >= rho))


def wslope(x, y, e, nb=2000, seed=5):
    x, y, w = np.asarray(x), np.asarray(y), 1 / np.asarray(e) ** 2
    def fit(i):
        A = np.vstack([np.ones(len(i)), x[i]]).T * np.sqrt(w[i])[:, None]
        return np.linalg.lstsq(A, y[i] * np.sqrt(w[i]), rcond=None)[0][1]
    b = fit(np.arange(len(x))); rng = np.random.default_rng(seed)
    bs = np.array([fit(rng.integers(0, len(x), len(x))) for _ in range(nb)])
    return b, float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))


def run(UD, UB, title, full=False):
    G = galaxy_points(UD, UB)
    res = []; nlev = nedge = 0
    for g, pts in sorted(G.items()):
        if sum(p[1] < 1.2e-10 for p in pts) < 5:
            nlev += 1; continue
        f = fit_a0(pts)
        if f is None:
            nedge += 1; continue
        t = T1[g]
        res.append(dict(g=g, la=f[0], e=max(f[1], 0.005), rchi=f[2], P1=math.log10(t['SBdisk']) if t['SBdisk'] > 0 else None,
                        P2=math.log10(t['SBeff']) if t['SBeff'] > 0 else None, P3=math.log10(t['L']) if t['L'] > 0 else None,
                        P4=math.log10(t['MHI'] / t['L']) if t['MHI'] > 0 and t['L'] > 0 else None, T=t['T']))
    la = np.array([r['la'] for r in res]); ee = np.array([r['e'] for r in res])
    print(f'== {title}: галактик с отбором {len(G)}, без запаса {nlev}, на краю сетки {nedge}, взято {len(res)}')
    print(f'   log a₀: медиана {np.median(la):.3f} (a₀ = {10 ** np.median(la):.3e}), разброс {np.std(la):.3f}, квартили {np.percentile(la, 25):.3f}…{np.percentile(la, 75):.3f}; '
          f'медиана ошибки {np.median(ee):.3f}; взвешенное среднее {np.sum(la / ee ** 2) / np.sum(1 / ee ** 2):.3f}')
    out = {}
    for key, nm in (('P1', 'П1 log SBdisk'), ('P2', 'П2 log SBeff'), ('P3', 'П3 log L'), ('P4', 'П4 log M_HI/L'), ('T', 'тип T')):
        sub = [r for r in res if r[key] is not None]
        x = [r[key] for r in sub]; y = [r['la'] for r in sub]; e = [r['e'] for r in sub]
        rho, pn, pp = perm(x, y)
        b, lo, hi = wslope(x, y, e)
        print(f'   {nm:14s} N={len(sub):3d}: ρ = {rho:+.3f}, p(≤) {pn:.4f}, p(≥) {pp:.4f}; наклон {b:+.3f} (95 %: {lo:+.3f}…{hi:+.3f})')
        out[key] = (rho, pn, pp, lo, hi)
    rho, pn, pp, lo, hi = out['P1']
    if rho <= -0.2 and pn <= 0.01:
        v = 'поддерживает А-166'
    elif rho >= 0.2 and pp <= 0.01:
        v = 'против (обратная связь)'
    elif abs(rho) < 0.15 and lo > -0.1 and hi < 0.1:
        v = 'против (связи нет)'
    else:
        v = 'не различить'
    print(f'   Вердикт по П1: {v}')
    if full:
        print('   по третям П1 (медиана log a₀):')
        sub = sorted([r for r in res if r['P1'] is not None], key=lambda r: r['P1'])
        k = len(sub) // 3
        for part, nm in ((sub[:k], 'нижняя'), (sub[k:2 * k], 'средняя'), (sub[2 * k:], 'верхняя')):
            print(f'     {nm}: log SBdisk {part[0]["P1"]:.2f}…{part[-1]["P1"]:.2f}, N={len(part)}, медиана log a₀ {np.median([r["la"] for r in part]):.3f}')
    return v


V = {}
V['main'] = run(0.5, 0.7, 'Основной: Υ_д 0,5, Υ_б 0,7', full=True)
V['0.4'] = run(0.4, 0.6, 'Υ_д 0,4, Υ_б 0,6')
V['0.6'] = run(0.6, 0.8, 'Υ_д 0,6, Υ_б 0,8')
print('Итог:', V)
