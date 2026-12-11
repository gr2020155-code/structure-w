"""Galaxy rotation from SPARC columns: step Sh2 of V-543 (R-209). Rules: sparc_rar_rules_2026-12-11.md.
usage: python -I -X utf8 sparc_rar.py <dir with SPARC_Lelli2016c.mrt and MassModels_Lelli2016c.mrt>"""
import sys
import numpy as np
from scipy.optimize import minimize_scalar
from scipy import odr

d = sys.argv[1]
KPC = 3.0857e19; KMS = 1e3
UD, UB = 0.5, 0.7

def data_lines(path):
    L = open(path, encoding='ascii').read().splitlines()
    last = max(i for i, s in enumerate(L) if s.startswith('-----'))
    return [s for s in L[last + 1:] if s.strip()]

def fw(s, a, b):  # bytes a..b, 1-based inclusive
    return s[a - 1:b].strip()

T1 = {}
for s in data_lines(f'{d}/SPARC_Lelli2016c.mrt'):
    s = s.ljust(113)
    T1[fw(s, 1, 11)] = dict(D=float(fw(s, 14, 19)), fD=int(fw(s, 25, 26)), Inc=float(fw(s, 27, 30)), L=float(fw(s, 35, 41)),
                            MHI=float(fw(s, 75, 81)), Vf=float(fw(s, 87, 91)), eVf=float(fw(s, 92, 96)), Q=int(fw(s, 97, 99)))
rows = []
for s in data_lines(f'{d}/MassModels_Lelli2016c.mrt'):
    s = s.ljust(76)
    rows.append((fw(s, 1, 11), float(fw(s, 13, 18)), float(fw(s, 20, 25)), float(fw(s, 27, 32)), float(fw(s, 34, 38)),
                 float(fw(s, 40, 45)), float(fw(s, 47, 52)), float(fw(s, 54, 59))))
print(f'Table1: {len(T1)} galaxies; Table2: {len(rows)} points, {len(set(r[0] for r in rows))} galaxies')

def sel_gal(g): return T1[g]['Q'] <= 2 and T1[g]['Inc'] >= 30.0
def points(scale_hubble=1.0):
    out = []
    for g, D, R, V, eV, Vg, Vd, Vb in rows:
        if not sel_gal(g) or V <= 0 or R <= 0 or eV / V >= 0.1: continue
        f = scale_hubble if T1[g]['fD'] == 1 else 1.0
        R2 = R * f; sq = np.sqrt(f)
        Vg2, Vd2, Vb2 = Vg * sq, Vd * sq, Vb * sq
        gobs = (V * KMS)**2 / (R2 * KPC)
        gbar = (Vg2 * abs(Vg2) + UD * Vd2 * abs(Vd2) + UB * Vb2 * abs(Vb2)) * KMS**2 / (R2 * KPC)
        out.append((g, R2, V, gobs, gbar))
    return out

P = points()
gals = sorted(set(p[0] for p in P))
print(f'selected: {len(P)} points, {len(gals)} galaxies; points with g_bar <= 0 (dropped from M3): {sum(1 for p in P if p[4] <= 0)}')

# M1
last_ratio, sl_obs, sl_bar = [], [], []
for g in gals:
    pp = sorted([p for p in P if p[0] == g and p[4] > 0], key=lambda p: p[1])
    if not pp: continue
    last_ratio.append(pp[-1][3] / pp[-1][4])
    Rm = pp[-1][1]; outer = [p for p in pp if p[1] >= Rm / 2]
    if len(outer) >= 4:
        lr = np.log([p[1] for p in outer]); sl_obs.append(np.polyfit(lr, np.log([p[2] for p in outer]), 1)[0])
        sl_bar.append(np.polyfit(lr, 0.5 * np.log([p[4] * p[1] * KPC for p in outer]), 1)[0])
last_ratio = np.array(last_ratio)
print(f'M1: g_obs/g_bar at last point: median {np.median(last_ratio):.2f}, quartiles {np.percentile(last_ratio, 25):.2f}-{np.percentile(last_ratio, 75):.2f}, '
      f'share > 1.5: {np.mean(last_ratio > 1.5):.1%} of {len(last_ratio)}')
print(f'    outer-half slope dlnV/dlnR ({len(sl_obs)} galaxies): V_obs median {np.median(sl_obs):+.3f}, V_bar median {np.median(sl_bar):+.3f}')

# M2
G2 = [g for g in T1 if sel_gal(g) and T1[g]['Vf'] > 0]
lv = np.log10([T1[g]['Vf'] for g in G2]); lm = np.log10([1e9 * (UD * T1[g]['L'] + 1.33 * T1[g]['MHI']) for g in G2])
s_dir, b_dir = np.polyfit(lv, lm, 1); s_inv = 1 / np.polyfit(lm, lv, 1)[0]
o = odr.ODR(odr.RealData(lv, lm), odr.unilinear, beta0=[4.0, 2.0]).run(); s_orth, b_orth = o.beta
print(f'M2 ({len(G2)} galaxies with V_flat): slope direct {s_dir:.2f}, inverse {s_inv:.2f}, orthogonal {s_orth:.2f}; '
      f'vertical rms about direct fit {np.std(lm - (s_dir * lv + b_dir)):.3f} dex, about orthogonal {np.sqrt(np.mean((lm - (s_orth * lv + b_orth))**2)):.3f} dex')

# M3
def rar(P, tag):
    gb = np.array([p[4] for p in P if p[4] > 0]); go = np.array([p[3] for p in P if p[4] > 0]); ng = len(set(p[0] for p in P if p[4] > 0))
    def rms(a0): return np.sqrt(np.mean((np.log10(go) - np.log10(gb / (1 - np.exp(-np.sqrt(gb / a0)))))**2))
    r = minimize_scalar(lambda x: rms(10**x), bounds=(-11.5, -9.0), method='bounded', options=dict(xatol=1e-5)); a0 = 10**r.x
    newton = np.sqrt(np.mean((np.log10(go) - np.log10(gb))**2))
    print(f'M3 {tag}: {len(gb)} points, {ng} galaxies; a0 = {a0:.3e} m/s^2, rms {rms(a0):.3f} dex; pure Newton rms {newton:.3f} dex')
    return gb, go, a0
gb, go, a0 = rar(P, 'main')
edges = np.arange(-12.5, -8.49, 0.5); lg = np.log10(gb); res = np.log10(go / gb)
for lo, hi in zip(edges[:-1], edges[1:]):
    m = (lg >= lo) & (lg < hi)
    if m.sum(): print(f'    log g_bar [{lo:.1f}, {hi:.1f}): n = {m.sum():4d}, median log(g_obs/g_bar) = {np.median(res[m]):+.3f}, rms {np.std(res[m]):.3f}')
rar(points(73 / 68.5), 'variant V (Hubble-flow D x 73/68.5)')
for h in (0.685, 0.735):
    H0 = h * 100 * KMS / (1e3 * KPC); print(f'info (not a test): c*H0/2pi at h = {h}: {2.998e8 * H0 / (2 * np.pi):.3e} m/s^2')
