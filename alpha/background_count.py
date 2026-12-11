"""Does the uniform background enter the count of field acts? (a) x = (a + g_bg)/a0; (b) law E with доматерия in galaxies (flat component F). R-216.
Rules: background_rules_2026-12-11.md. usage: python -P -E -X utf8 background_count.py <SPARC dir>"""
import sys
import numpy as np
from scipy.optimize import minimize_scalar

d = sys.argv[1]
KPC = 3.0857e19; KMS = 1e3; C = 2.99792458e8; G = 6.674e-11
def data_lines(path):
    L = open(path, encoding='ascii').read().splitlines()
    last = max(i for i, s in enumerate(L) if s.startswith('-----'))
    return [s for s in L[last + 1:] if s.strip()]
T1 = {}
for s in data_lines(f'{d}/SPARC_Lelli2016c.mrt'):
    t = s.split(); assert len(t) == 19, s
    T1[t[0]] = dict(Inc=float(t[5]), Q=int(t[17]))
P = []
for s in data_lines(f'{d}/MassModels_Lelli2016c.mrt'):
    t = s.split(); assert len(t) == 10, s
    g = t[0]; R, V, eV, Vg, Vd, Vb = (float(x) for x in t[2:8])
    if not (T1[g]['Q'] <= 2 and T1[g]['Inc'] >= 30.0) or V <= 0 or R <= 0 or eV / V >= 0.1: continue
    V2b = Vg * abs(Vg) + 0.5 * Vd * abs(Vd) + 0.7 * Vb * abs(Vb)
    if V2b <= 0: continue
    P.append((g, R, V, V2b))
gal = np.array([p[0] for p in P]); R = np.array([p[1] for p in P]); V = np.array([p[2] for p in P]); V2b = np.array([p[3] for p in P])
conv = KMS**2 / KPC
gbar = V2b / R * conv; gobs = V**2 / R * conv
last = {}
for i, g in enumerate(gal):
    if g not in last or R[i] > R[last[g]]: last[g] = i
V2last = np.array([V2b[last[g]] for g in gal])
print(f'points {len(R)}, galaxies {len(last)}')

def solve(aN, a0, gbg):  # a*(1 - exp(-(a+gbg)/a0)) = aN
    lo = np.log(aN); hi = np.log(aN + np.sqrt(aN * a0) + a0)
    for _ in range(80):
        mid = 0.5 * (lo + hi); a = np.exp(mid); f = a * (-np.expm1(-(a + gbg) / a0)) - aN
        lo = np.where(f < 0, mid, lo); hi = np.where(f < 0, hi, mid)
    return np.exp(0.5 * (lo + hi))
def fit(aN, gbg):
    def rms(x): return np.sqrt(np.mean((np.log10(gobs) - np.log10(solve(aN, 10**x, gbg)))**2))
    r = minimize_scalar(rms, bounds=(-12.0, -8.0), method='bounded', options=dict(xatol=1e-4)); return 10**r.x, r.fun

rho_m = 0.297 * 3 * (0.685 * 100 * KMS / (1e3 * KPC))**2 / (8 * np.pi * G)
gfull = 4 * np.pi * G * rho_m * C / (0.685 * 100 * KMS / (1e3 * KPC))
print(f'T1: full background 4 pi G rho_m c/H0 = {gfull:.3e} m/s^2')
gbgs = [0, 1e-13, 3e-13, 1e-12, 3e-12, 1e-11, 3e-11, 1e-10, gfull]; res1 = []
for gb in gbgs:
    a0, r = fit(gbar, gb); res1.append(r); print(f'  g_bg = {gb:.2e}: a0 = {a0:.3e}, rms {r:.4f}')
r0 = res1[0]; lim = None
for (g1, q1), (g2, q2) in zip(zip(gbgs[1:], res1[1:]), zip(gbgs[2:], res1[2:])):
    if q1 <= r0 + 0.01 < q2:
        lim = 10**(np.log10(g1) + (r0 + 0.01 - q1) / (q2 - q1) * (np.log10(g2) - np.log10(g1))); break
if lim is None and res1[1] > r0 + 0.01: lim = gbgs[1]
if lim: print(f'  upper limit g_bg (rms <= rms0 + 0.01): {lim:.2e} m/s^2 -> gathering radius R = {lim / (4 * np.pi * G * rho_m) / (KPC * 1e3):.1f} Mpc')
print(f'  verdict (a): {"rejected" if res1[-1] > r0 + 0.05 else "not rejected"} (rms full {res1[-1]:.4f} vs {r0:.4f})')
print('T2: доматерия in galaxies, flat component g_d = F V_bar,last^2 / R')
Fs = [0, 0.25, 0.5, 1, 2, 4, 6.3]; res2 = []
for F in Fs:
    aN = gbar + F * V2last / R * conv; a0, r = fit(aN, 0.0); res2.append(r); print(f'  F = {F:4.2f}: a0 = {a0:.3e}, rms {r:.4f}')
scan = np.linspace(0, 1.0, 41); rs = [fit(gbar + F * V2last / R * conv, 0.0)[1] for F in scan]
Fbest = scan[int(np.argmin(rs))]; rmin = min(rs); Fok = max(F for F, q in zip(scan, rs) if q <= rmin + 0.01)
print(f'  best F = {Fbest:.3f} (rms {rmin:.4f}); largest F with rms <= min + 0.01: {Fok:.3f}')
print(f'  verdict: доматерия at cosmic ratio (F = 6.3) {"excluded" if res2[-1] > rmin + 0.05 else "not excluded"} under law E')
