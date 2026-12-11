"""Р-221: широкие пары Gaia при А-164. Правила — wb_rules_2026-12-11.md (коммиты e2ad3fd, d3fe9e1)."""
import math, sys
import numpy as np

G = 6.674e-11; MSUN = 1.989e30; AU = 1.495978707e11; PC = 3.0857e16; PC_AU = 206264.806
C = 2.998e8; H0 = 73.5e3 / (1e6 * PC); ASTAR = C * H0
GGAL = (229e3) ** 2 / (8.18e3 * PC)
K = 4.74047e-3  # км/с на (мсек/год · пк)
BANDS = [('R', -9.0, -7.5), ('B1', -9.5, -9.0), ('B2', -10.0, -9.5), ('B3', -10.5, -10.0), ('B4', -11.0, -10.5)]
RNG = np.random.default_rng(20261211)


def mass_table(path):
    lines = open(path, encoding='utf-8', errors='replace').read().splitlines()
    i0 = next(i for i, l in enumerate(lines) if l.startswith('#SpT'))
    cols = lines[i0].lstrip('#').split()
    jg, jm = cols.index('M_G'), cols.index('Msun')
    mg, ms = [], []
    for l in lines[i0 + 1:]:
        if l.startswith('#'):
            break
        p = l.split()
        if len(p) <= max(jg, jm):
            continue
        try:
            a, b = float(p[jg]), float(p[jm])
        except ValueError:
            continue
        mg.append(a); ms.append(b)
    mg, ms = np.array(mg), np.array(ms)
    o = np.argsort(mg)
    return mg[o], ms[o]


def unit(ra, dec):
    a, d = np.radians(ra), np.radians(dec)
    n = np.stack([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)], -1)
    e = np.stack([-np.sin(a), np.cos(a), np.zeros_like(a)], -1)
    u = np.stack([-np.sin(d) * np.cos(a), -np.sin(d) * np.sin(a), np.cos(d)], -1)
    return n, e, u


def dot(a, b):
    return np.sum(a * b, -1)


def load(npz, mlr):
    D = dict(np.load(npz, allow_pickle=False))
    N0 = len(D['ra1'])
    log = [f'после ϖ > 5 и R_chance_align < 0,01: {N0}']
    m = np.ones(N0, bool)
    if 'binary_type' in D:
        m &= np.char.strip(D['binary_type'].astype('U')) == 'MSMS'; log.append(f'MSMS: {m.sum()}')
    for i in '12':
        m &= D['parallax' + i] / D['parallax_error' + i] > 20
    log.append(f'ϖ/σ > 20: {m.sum()}')
    m &= np.abs(D['parallax1'] - D['parallax2']) < 3 * np.hypot(D['parallax_error1'], D['parallax_error2']); log.append(f'параллаксы согласны: {m.sum()}')
    if 'ruwe1' in D:
        m &= (D['ruwe1'] < 1.2) & (D['ruwe2'] < 1.2); log.append(f'RUWE < 1,2: {m.sum()}')
    n1, e1, u1 = unit(D['ra1'], D['dec1']); n2, e2, u2 = unit(D['ra2'], D['dec2'])
    theta = np.degrees(np.arccos(np.clip(dot(n1, n2), -1, 1))) * 3600
    m &= theta >= 2; log.append(f'разнос ≥ 2″: {m.sum()}')
    w1, w2 = D['parallax_error1'] ** -2, D['parallax_error2'] ** -2
    pbar = (D['parallax1'] * w1 + D['parallax2'] * w2) / (w1 + w2)
    d = 1000 / pbar
    mg_t, ms_t = mass_table(mlr)
    MG1 = D['phot_g_mean_mag1'] + 5 * np.log10(pbar / 100); MG2 = D['phot_g_mean_mag2'] + 5 * np.log10(pbar / 100)
    m &= (MG1 >= 4) & (MG1 <= 14) & (MG2 >= 4) & (MG2 <= 14); log.append(f'M_G в 4…14: {m.sum()}')
    M = np.interp(MG1, mg_t, ms_t) + np.interp(MG2, mg_t, ms_t)
    s = theta * d  # а.е.
    V1 = K * d[:, None] * (D['pmra1'][:, None] * e1 + D['pmdec1'][:, None] * u1)
    V2 = K * d[:, None] * (D['pmra2'][:, None] * e2 + D['pmdec2'][:, None] * u2)
    mid = n1 + n2; mid /= np.linalg.norm(mid, axis=-1, keepdims=True)
    t = n2 - n1; t -= dot(t, mid)[:, None] * mid; t /= np.linalg.norm(t, axis=-1, keepdims=True)
    k = np.cross(mid, t)
    dV = V2 - V1
    vperp = dot(dV, k); vpar = dot(dV, t)
    sv = K * d * np.sqrt((D['pmra_error1'] * dot(e1, k)) ** 2 + (D['pmdec_error1'] * dot(u1, k)) ** 2
                         + (D['pmra_error2'] * dot(e2, k)) ** 2 + (D['pmdec_error2'] * dot(u2, k)) ** 2)
    Vtk = dot(0.5 * (V1 + V2), k)
    vc = np.sqrt(G * M * MSUN / (s * AU)) / 1e3
    vt = np.abs(vperp) / vc; svt = sv / vc
    m &= svt <= 0.1; log.append(f'σ_ṽ ≤ 0,1: {m.sum()}')
    aN = G * M * MSUN / (s * AU) ** 2
    la = np.log10(aN)
    m &= (la >= -11.0) & (la < -7.5); log.append(f'в полосах (log a_N от −11 до −7,5): {m.sum()}')
    out = dict(vt=vt[m], svt=svt[m], M=M[m], s=s[m], d=d[m], la=la[m], Vtk=Vtk[m], vc=vc[m], vpar=vpar[m],
               sep_cat=D['sep_AU'][m] if 'sep_AU' in D else None, theta=theta[m])
    return out, log, (mg_t, ms_t)


def mc_orbits(alpha, nmc=200000, seed=1):
    r = np.random.default_rng(seed)
    e = r.random(nmc) ** (1 / (alpha + 1)); e = np.minimum(e, 0.999)
    Mn = r.random(nmc) * 2 * np.pi
    E = np.where(e < 0.8, Mn, np.pi)
    for _ in range(50):
        E = E - (E - e * np.sin(E) - Mn) / (1 - e * np.cos(E))
    rr = 1 - e * np.cos(E)
    pos = np.stack([np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E), np.zeros(nmc)], -1)
    vel = np.stack([-np.sin(E), np.sqrt(1 - e * e) * np.cos(E), np.zeros(nmc)], -1) / rr[:, None]
    q = r.normal(size=(nmc, 4)); q /= np.linalg.norm(q, axis=1, keepdims=True)
    w, x, y, z = q.T
    R = np.stack([np.stack([1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)], -1),
                  np.stack([2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)], -1),
                  np.stack([2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)], -1)], -2)
    P = np.einsum('nij,nj->ni', R, pos); V = np.einsum('nij,nj->ni', R, vel)
    s = np.hypot(P[:, 0], P[:, 1])
    tx, ty = P[:, 0] / s, P[:, 1] / s
    vperp = -V[:, 0] * ty + V[:, 1] * tx
    vpar = V[:, 0] * tx + V[:, 1] * ty
    return dict(s=s, p=s / rr, vtN=vperp * np.sqrt(s), vpN=vpar * np.sqrt(s), zs=P[:, 2] / s)


def boost_table(model, a0):
    la = np.linspace(-14, -6, 1601); aN = 10 ** la
    if model == 'N':
        return la, np.ones_like(la)
    xf = {'E': lambda a: a / a0, 'C': lambda a: (a + GGAL) / a0, 'V': lambda a: np.hypot(a, GGAL) / a0}[model]
    lo = aN.copy(); hi = aN / (-np.expm1(-xf(aN)))
    for _ in range(80):
        mid = np.sqrt(lo * hi)
        big = mid * (-np.expm1(-xf(mid))) > aN
        hi = np.where(big, mid, hi); lo = np.where(big, lo, mid)
    return la, np.sqrt(lo * hi) / aN


def simulate(obs, orb, beta, model, a0, ksamp=200, seed=7):
    r = np.random.default_rng(seed)
    w = orb['s'] ** (beta - 1); w = w / w.sum()
    la_t, b_t = boost_table(model, a0)
    n = len(obs['s'])
    res = np.empty((n, ksamp)); res[:] = np.nan
    for i0 in range(0, n, 2000):
        sl = slice(i0, min(n, i0 + 2000)); m = sl.stop - sl.start
        idx = r.choice(len(w), size=(m, ksamp), p=w)
        s = obs['s'][sl][:, None]; M = obs['M'][sl][:, None]
        rr = s / orb['p'][idx]
        b = np.interp(np.log10(G * M * MSUN / (rr * AU) ** 2), la_t, b_t)
        sb = np.sqrt(b)
        vc = obs['vc'][sl][:, None]
        spur = obs['Vtk'][sl][:, None] * (orb['zs'][idx] * s) / (obs['d'][sl][:, None] * PC_AU) / vc
        sign = r.choice([-1.0, 1.0], size=(m, ksamp))
        sv = obs['svt'][sl][:, None]
        vperp = orb['vtN'][idx] * sb + sign * spur + r.normal(size=(m, ksamp)) * sv
        vpar = orb['vpN'][idx] * sb + r.normal(size=(m, ksamp)) * sv
        cut = np.hypot(vperp, vpar) <= np.sqrt(5.0 / M) + 2 * sv
        res[sl] = np.where(cut, np.abs(vperp), np.nan)
    return res


def band_idx(la):
    return {nm: (la >= lo) & (la < hi) for nm, lo, hi in BANDS}


def q_obs(vt, bi):
    ref = np.median(vt[bi['R']])
    q = {nm: np.median(vt[bi[nm]]) / ref for nm, _, _ in BANDS}
    low = bi['B3'] | bi['B4']
    q['low'] = np.median(vt[low]) / ref
    return q


def q_sim(sim, bi):
    ref = np.nanmedian(sim[bi['R']])
    q = {nm: np.nanmedian(sim[bi[nm]]) / ref for nm, _, _ in BANDS}
    q['low'] = np.nanmedian(sim[bi['B3'] | bi['B4']]) / ref
    return q


def main(npz, mlr):
    obs, log, (mg_t, ms_t) = load(npz, mlr)
    print('Отбор:', '; '.join(log))
    print(f'Таблица масс: M_G {mg_t.min():.2f}…{mg_t.max():.2f}; M(M_G=4) = {np.interp(4, mg_t, ms_t):.2f}, M(M_G=14) = {np.interp(14, mg_t, ms_t):.3f} M☉')
    if obs['sep_cat'] is not None:
        print(f"Сверка разноса со столбцом sep_AU: медиана |s/sep_AU − 1| = {np.median(np.abs(obs['s'] / obs['sep_cat'] - 1)):.4f}")
    bi = band_idx(obs['la'])
    print()
    print('Полосы:  N пар, медиана M (M☉), s (а.е.), d (пк), σ_ṽ; медиана ṽ; доля ṽ > 2; медиана |V_t,k| (км/с)')
    for nm, lo, hi in BANDS:
        b = bi[nm]
        print(f"  {nm:3s} [{lo:+.1f},{hi:+.1f}): {b.sum():6d}  M {np.median(obs['M'][b]):.2f}  s {np.median(obs['s'][b]):8.0f}  d {np.median(obs['d'][b]):5.0f}  "
              f"σ_ṽ {np.median(obs['svt'][b]):.3f}  ṽ {np.median(obs['vt'][b]):.3f}  >2: {np.mean(obs['vt'][b] > 2):.3f}  |V_t,k| {np.median(np.abs(obs['Vtk'][b])):.1f}")
    qo = q_obs(obs['vt'], bi)
    boots = []
    rb = np.random.default_rng(99)
    idx_b = {nm: np.where(bi[nm])[0] for nm, _, _ in BANDS}
    for _ in range(300):
        sel = np.zeros(len(obs['vt']), bool); vt_b = []
        bb = {}
        for nm, _, _ in BANDS:
            ii = rb.choice(idx_b[nm], size=len(idx_b[nm]), replace=True)
            bb[nm] = obs['vt'][ii]
        ref = np.median(bb['R'])
        boots.append(dict({nm: np.median(bb[nm]) / ref for nm, _, _ in BANDS}, low=np.median(np.concatenate([bb['B3'], bb['B4']])) / ref))
    sboot = {k: float(np.std([b[k] for b in boots])) for k in qo}
    print()
    print('Данные: Q (медиана ṽ полосы / медиана ṽ в R) ± бутстреп')
    print('  ' + '  '.join(f'{k}: {qo[k]:.3f}±{sboot[k]:.3f}' for k in ['B1', 'B2', 'B3', 'B4', 'low']))
    # систематика по α
    med = {}
    for al in (1.0, 1.2, 1.4):
        o = mc_orbits(al)
        w = o['s'] ** 0.6
        srt = np.argsort(np.abs(o['vtN'])); cw = np.cumsum(w[srt]); med[al] = np.abs(o['vtN'])[srt][np.searchsorted(cw, cw[-1] / 2)]
    ssys = max(0.03, abs(med[1.4] / med[1.0] - 1) / 2)
    print(f'Ньютон, медиана ṽ_N (β = 1,6): α=1,0 {med[1.0]:.3f}, α=1,2 {med[1.2]:.3f}, α=1,4 {med[1.4]:.3f} -> σ_sys = {ssys:.3f}')
    print()
    results = {}
    for title, al, beta, n in (('Основной: α = 1,2, β = 1,6, n = 6', 1.2, 1.6, 6.0), ('α = 1,0', 1.0, 1.6, 6.0), ('α = 1,4', 1.4, 1.6, 6.0),
                               ('β = 1,0', 1.2, 1.0, 6.0), ('n = 2π', 1.2, 1.6, 2 * math.pi)):
        orb = mc_orbits(al)
        a0 = ASTAR / n
        line = f'== {title}\n'
        qs = {}
        for mdl in ('N', 'E', 'C', 'V'):
            sim = simulate(obs, orb, beta, mdl, a0)
            qs[mdl] = q_sim(sim, bi)
            frac = np.mean(np.isnan(sim))
            line += f"  {mdl}: " + '  '.join(f'{k} {qs[mdl][k]:.3f}' for k in ['B1', 'B2', 'B3', 'B4', 'low']) + f'   (срезано отбором {frac:.3f})\n'
        sig = math.hypot(sboot['low'], ssys)
        dE = abs(qo['low'] - qs['E']['low']); dN = abs(qo['low'] - qs['N']['low'])
        if dE <= 2 * sig and dN >= 3 * sig:
            v = 'поддерживает А-164'
        elif dE >= 3 * sig:
            v = 'против А-164'
        else:
            v = 'не различить'
        line += (f"  «Слабые»: данные {qo['low']:.3f}, N {qs['N']['low']:.3f}, E {qs['E']['low']:.3f}, C {qs['C']['low']:.3f}, V {qs['V']['low']:.3f}; σ = {sig:.3f}; "
                 f"|данные − E| = {dE / sig:.1f}σ, |данные − N| = {dN / sig:.1f}σ, |данные − C| = {abs(qo['low'] - qs['C']['low']) / sig:.1f}σ -> {v}")
        print(line)
        results[title] = v
    print('Итог по вариантам:', results)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
