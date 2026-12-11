"""Test of the factor a*/a0 = 3, pi, 2pi with per-galaxy Upsilon and chi^2 on velocity errors (form E). R-213.
Rules: factor2_rules_2026-12-11.md. usage: python -P -E -X utf8 factor2_chi2.py <SPARC dir>"""
import sys
import numpy as np

d = sys.argv[1]
KPC = 3.0857e19; KMS = 1e3; C = 2.99792458e8

def data_lines(path):
    L = open(path, encoding='ascii').read().splitlines()
    last = max(i for i, s in enumerate(L) if s.startswith('-----'))
    return [s for s in L[last + 1:] if s.strip()]
T1 = {}
for s in data_lines(f'{d}/SPARC_Lelli2016c.mrt'):
    t = s.split(); assert len(t) == 19, s
    T1[t[0]] = dict(fD=int(t[4]), Inc=float(t[5]), Q=int(t[17]))
P = []
for s in data_lines(f'{d}/MassModels_Lelli2016c.mrt'):
    t = s.split(); assert len(t) == 10, s
    g = t[0]; R, V, eV, Vg, Vd, Vb = (float(x) for x in t[2:8])
    if not (T1[g]['Q'] <= 2 and T1[g]['Inc'] >= 30.0) or V <= 0 or R <= 0 or eV / V >= 0.1: continue
    P.append((g, R, V, eV, Vg, Vd, Vb, T1[g]['fD']))
P.sort(key=lambda p: p[0])
gal = np.array([p[0] for p in P]); R, V, eV, Vg, Vd, Vb, fD = (np.array([p[i] for p in P], dtype=float) for i in range(1, 8))
starts = np.r_[0, np.where(gal[1:] != gal[:-1])[0] + 1]; NG = len(starts); N = len(R)
def sq(x): return x * np.abs(x)
UPS = 0.5 * 10**np.linspace(np.log10(0.2 / 0.5), np.log10(1.0 / 0.5), 71)
prior = ((np.log10(UPS) - np.log10(0.5)) / 0.1)**2

def a_E(aN, a0):
    lo = np.log(aN); hi = np.log(aN + np.sqrt(aN * a0) + a0)
    for _ in range(70):
        mid = 0.5 * (lo + hi); a = np.exp(mid)
        f = a * (-np.expm1(-a / a0)) - aN
        lo = np.where(f < 0, mid, lo); hi = np.where(f < 0, hi, mid)
    return np.exp(0.5 * (lo + hi))

def chi2_grid(a0, scale):  # returns per-galaxy chi2 on the Upsilon grid (NG x NU)
    f = np.where(fD == 1, scale, 1.0)
    gbar = (sq(Vg)[:, None] + UPS[None, :] * (sq(Vd) + 1.4 * sq(Vb))[:, None]) * KMS**2 / (R[:, None] * KPC)  # f cancels
    gbar = np.maximum(gbar, 1e-14)
    a = a_E(gbar, a0)
    Vm = np.sqrt(a * (R * f)[:, None] * KPC) / KMS
    c2 = ((V[:, None] - Vm) / eV[:, None])**2
    return np.add.reduceat(c2, starts, axis=0)

ks = 10**np.linspace(np.log10(2), np.log10(12), 61)
special = {'3': 3.0, 'pi': np.pi, '2pi': 2 * np.pi}
verdicts = {}
for sname, (scale, h) in {'73': (1.0, 0.735), '68.5': (73 / 68.5, 0.685)}.items():
    astar = C * h * 100 * KMS / (1e3 * KPC)
    for mode in ('prior', 'free'):
        def total(k):
            G = chi2_grid(astar / k, scale) + (prior[None, :] if mode == 'prior' else 0.0)
            j = np.argmin(G, axis=1); return G[np.arange(NG), j].sum(), UPS[j]
        scan = [total(k)[0] for k in ks]; i = int(np.argmin(scan)); kmin = ks[i]; c2min, umin = total(kmin)
        dof = N - NG - 1; nu = c2min / dof
        line = f'scale ({sname}), {mode}: k_min = {kmin:.2f} (a0 = {astar / kmin:.3e}), chi2_min = {c2min:.1f}, chi2_nu = {nu:.2f}, median Ups {np.median(umin):.2f}'
        ds = {}
        for nm, k in special.items():
            c2, u = total(k); ds[nm] = (c2 - c2min) / nu; line += f'; {nm}: Delta {ds[nm]:.1f} (Ups {np.median(u):.2f})'
        print(line)
        verdicts[(sname, mode)] = ds
print('criterion: excluded if Delta > 25; preferred if Delta difference > 10')
for key, ds in verdicts.items():
    ex = [nm for nm, v in ds.items() if v > 25]; pref = '2pi over 3' if ds['3'] - ds['2pi'] > 10 else '3 over 2pi' if ds['2pi'] - ds['3'] > 10 else 'none'
    print(f'  {key}: excluded {ex}; preferred {pref}')
same = len({tuple(sorted(nm for nm, v in ds.items() if v > 25)) for ds in verdicts.values()}) == 1
print(f'verdict counted: {"yes (all four agree)" if same else "no - not decided"}')
