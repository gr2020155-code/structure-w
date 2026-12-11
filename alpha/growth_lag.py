"""Does the rotation excess follow the lag (potential) or the lag step (field)? R-210. Rules: growth_lag_rules_2026-12-11.md.
usage: python -P -E -X utf8 growth_lag.py <dir with SPARC_Lelli2016c.mrt and MassModels_Lelli2016c.mrt>"""
import sys
import numpy as np
from scipy.stats import spearmanr

d = sys.argv[1]
KPC = 3.0857e19; C2 = 2.99792458e5**2  # km^2/s^2
UD, UB = 0.5, 0.7

def data_lines(path):
    L = open(path, encoding='ascii').read().splitlines()
    last = max(i for i, s in enumerate(L) if s.startswith('-----'))
    return [s for s in L[last + 1:] if s.strip()]

T1 = {}
for s in data_lines(f'{d}/SPARC_Lelli2016c.mrt'):
    t = s.split(); assert len(t) == 19, s
    T1[t[0]] = dict(Inc=float(t[5]), Q=int(t[17]))
G = {}
for s in data_lines(f'{d}/MassModels_Lelli2016c.mrt'):
    t = s.split(); assert len(t) == 10, s
    G.setdefault(t[0], []).append(tuple(float(x) for x in t[2:8]))  # R, V, eV, Vg, Vd, Vb

def potential(R, g):  # km^2/s^2: V(R_last)^2 + int_R^R_last g dR (g in km^2/s^2/kpc, R in kpc)
    tail = g[-1] * R[-1]
    seg = 0.5 * (g[1:] + g[:-1]) * np.diff(R)
    return tail + np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]])

E, LG, LDB, LDO, rho, edge = [], [], [], [], [], []
for gname, pts in G.items():
    if not (T1[gname]['Q'] <= 2 and T1[gname]['Inc'] >= 30.0): continue
    a = np.array(sorted(pts)); R, V, eV, Vg, Vd, Vb = a.T
    ok = R > 0; R, V, eV, Vg, Vd, Vb = R[ok], V[ok], eV[ok], Vg[ok], Vd[ok], Vb[ok]
    V2bar = Vg * abs(Vg) + UD * Vd * abs(Vd) + UB * Vb * abs(Vb)
    gbar = V2bar / R; gobs = V * V / R
    dbar = potential(R, gbar) / C2; dobs = potential(R, gobs) / C2
    sel = (V > 0) & (eV / np.where(V > 0, V, 1) < 0.1) & (gbar > 0)
    if sel.sum() == 0: continue
    e = np.log10(gobs[sel] / gbar[sel])
    E += list(e); LG += list(np.log10(gbar[sel] * 1e6 / KPC)); LDB += list(np.log10(np.clip(dbar[sel], 1e-30, None))); LDO += list(np.log10(dobs[sel]))
    if sel.sum() >= 5: rho.append(spearmanr(e, dobs[sel])[0])
    i = np.where(sel)[0][-1]
    edge.append((e[-1], dobs[i], dobs[i] + V[i]**2 * np.log(10) / C2))
E, LG, LDB, LDO = map(np.array, (E, LG, LDB, LDO))
print(f'points {len(E)}, galaxies {len(edge)}; points with delta_bar <= 0: {(LDB < -29).sum()}')

def binned_rms(x, y, nb=20):
    o = np.argsort(x); r = []
    for part in np.array_split(o, nb): r += list(y[part] - np.median(y[part]))
    return np.sqrt(np.mean(np.square(r)))
rg, rdb, rdo = binned_rms(LG, E), binned_rms(LDB, E), binned_rms(LDO, E)
print(f'M1: rms of E about the median of 20 equal bins: by g_bar {rg:.3f}, by delta_bar {rdb:.3f}, by delta_obs {rdo:.3f} dex; '
      f'ratio min(delta)/g_bar = {min(rdb, rdo) / rg:.2f}')
print(f'    range: log g_bar {LG.min():.2f}..{LG.max():.2f}; log delta_bar {LDB.min():.2f}..{LDB.max():.2f}; log delta_obs {LDO.min():.2f}..{LDO.max():.2f}')
rho = np.array(rho)
print(f'M2 ({len(rho)} galaxies with >= 5 points): Spearman rho(E, delta_obs) along radius: median {np.median(rho):+.3f}, share rho < 0: {np.mean(rho < 0):.1%}')
d_sun = 6.674e-11 * 1.989e30 / (1.496e11 * 2.99792458e8**2); d_mw = (550.0**2 / 2) / C2
ed = np.array(edge); big = ed[:, 0] > 0.5
print(f'M3: delta at Earth orbit: Sun {d_sun:.3e}, Galaxy (v_esc 550 km/s, memory) {d_mw:.3e}, sum {d_sun + d_mw:.3e}')
print(f'    galaxies with E_last > 0.5: {big.sum()} of {len(ed)}; of them delta_obs+ below Sun+Galaxy: {np.mean(ed[big, 2] < d_sun + d_mw):.1%}, '
      f'below Sun alone: {np.mean(ed[big, 2] < d_sun):.1%}; median delta_obs+ at the edge {np.median(ed[big, 2]):.2e}')
lo, hi = min(rdb, rdo), rg
verdict_P = ('rejected' if (lo >= 2 * hi and np.median(rho) < 0 and np.mean(ed[big, 2] < d_sun + d_mw) > 0.5)
             else 'passes' if lo <= 1.2 * hi else 'not decided')
print(f'verdict: form (P, lag) {verdict_P}; form (N, field) M1 {"passes" if rg <= 0.15 else "fails"} (rms_g {rg:.3f})')
