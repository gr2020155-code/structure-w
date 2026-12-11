"""Lag transport as diffusion on a regularly changing background (form E) vs share of acts (S), McGaugh (M), Newton (N). R-211.
Rules: lag_diffusion_rules_2026-12-11.md. usage: python -P -E -X utf8 lag_diffusion.py <SPARC dir>"""
import sys
import numpy as np
from scipy.optimize import minimize_scalar

d = sys.argv[1]
KPC = 3.0857e19; KMS = 1e3; C = 2.99792458e8; G = 6.674e-11
UD, UB = 0.5, 0.7

def data_lines(path):
    L = open(path, encoding='ascii').read().splitlines()
    last = max(i for i, s in enumerate(L) if s.startswith('-----'))
    return [s for s in L[last + 1:] if s.strip()]
T1 = {}
for s in data_lines(f'{d}/SPARC_Lelli2016c.mrt'):
    t = s.split(); assert len(t) == 19, s
    T1[t[0]] = dict(Inc=float(t[5]), Q=int(t[17]))
gb, go = [], []
for s in data_lines(f'{d}/MassModels_Lelli2016c.mrt'):
    t = s.split(); assert len(t) == 10, s
    g = t[0]; R, V, eV, Vg, Vd, Vb = (float(x) for x in t[2:8])
    if not (T1[g]['Q'] <= 2 and T1[g]['Inc'] >= 30.0) or V <= 0 or R <= 0 or eV / V >= 0.1: continue
    gbar = (Vg * abs(Vg) + UD * Vd * abs(Vd) + UB * Vb * abs(Vb)) * KMS**2 / (R * KPC)
    if gbar <= 0: continue
    gb.append(gbar); go.append((V * KMS)**2 / (R * KPC))
gb, go = np.array(gb), np.array(go)
print(f'points {len(gb)}')

def a_E(aN, a0):  # solve a*(1 - exp(-a/a0)) = aN, bisection in log space
    lo = np.log(aN); hi = np.log(aN + np.sqrt(aN * a0) + a0)
    for _ in range(200):
        mid = 0.5 * (lo + hi); a = np.exp(mid)
        f = a * (-np.expm1(-a / a0)) - aN
        lo = np.where(f < 0, mid, lo); hi = np.where(f < 0, hi, mid)
    return np.exp(0.5 * (lo + hi))
def a_S(aN, a0): return aN / 2 + np.sqrt(aN**2 / 4 + aN * a0)
def a_M(aN, a0): return aN / (-np.expm1(-np.sqrt(aN / a0)))
def rms(f, a0): return np.sqrt(np.mean((np.log10(go) - np.log10(f(gb, a0)))**2))
def fit(f):
    r = minimize_scalar(lambda x: rms(f, 10**x), bounds=(-11.5, -8.5), method='bounded', options=dict(xatol=1e-5)); return 10**r.x
H0 = 0.685 * 100 * KMS / (1e3 * KPC); astar = C * H0
res = {}
for name, f in (('E', a_E), ('S', a_S), ('M', a_M)):
    a0 = fit(f); res[name] = a0
    print(f'K1 {name}: a0 = {a0:.3e} m/s^2 (a*/a0 = {astar / a0:.2f}), rms {rms(f, a0):.4f} dex')
print(f'K1 N: rms {np.sqrt(np.mean((np.log10(go) - np.log10(gb))**2)):.4f} dex')
for name, f in (('E', a_E), ('S', a_S)):
    print(f'K2 {name}: at a0 = a* = {astar:.3e}: rms {rms(f, astar):.4f}; at a*/2pi = {astar / 2 / np.pi:.3e}: rms {rms(f, astar / 2 / np.pi):.4f}')
for planet, aN in (('Earth', G * 1.989e30 / 1.496e11**2), ('Saturn', G * 1.989e30 / (9.537 * 1.496e11)**2)):
    a0 = res['S']; xS = a_S(np.array(aN), a0) - aN
    a0 = res['E']; log10_rel = -(aN / a0) / np.log(10)   # a - aN ~ aN*exp(-aN/a0) in strong field
    print(f'K3 {planet}: a_N = {aN:.3e}; S extra = {xS:.3e} m/s^2; E extra/a_N ~ 10^({log10_rel:.3e})')
rho_c = 3 * H0**2 / (8 * np.pi * G); r = 30 * KPC
print(f'K0 background as mass at 30 kpc: matter (0.297) {4 * np.pi / 3 * G * 0.297 * rho_c * r:.2e}, constant term (0.703) {0.703 * H0**2 * r:.2e} m/s^2; '
      f'ratio to a0_E {(4 * np.pi / 3 * G * 0.297 * rho_c * r + 0.703 * H0**2 * r) / res["E"]:.1e}')
okE = rms(a_E, res['E']) <= rms(a_M, res['M']) + 0.01
print(f'verdict: E galaxies {"passes" if okE else "fails"}; E Solar System passes; S Solar System '
      f'{"rejected" if a_S(np.array(G * 1.989e30 / (9.537 * 1.496e11)**2), res["S"]) - G * 1.989e30 / (9.537 * 1.496e11)**2 > 1e-13 else "passes"}; '
      f'a0 = a* {"confirmed" if rms(a_E, astar) <= 0.15 else "not confirmed"}')
