"""How many new figure-eights (ordinary matter born with a constant share) the FRB dispersion allows (R-160).
Rules: new_eights_rules_2026-11-29.md (committed before the run, cea1aa7). Data: frb_localized_2025.txt (D-97).
DM = int n_e/(1+z)^2 dz/g (from V-374). Old stock: n_e ~ (1+z)^3; new eights with constant share: n_e constant.
usage: python -P -E -X utf8 new_eights.py <frb_localized_2025.txt>"""
import sys
import numpy as np
from math import pi, sqrt
from scipy.integrate import quad
from scipy.optimize import minimize

C_CM, G_CGS, MP, PC = 2.99792458e10, 6.67430e-8, 1.67262192e-24, 3.0856775814913673e18
OR, OM = 4.573e-5, 0.2973
rows = [l.strip().split(',') for l in open(sys.argv[1], encoding='utf-8') if l.startswith('FRB')]
ALL = np.array([[float(r[1]), float(r[2]), float(r[3])] for r in rows])


def E(z):
    return sqrt(OR * (1 + z) ** 4 + OM * (1 + z) ** 3 + 1 - OR - OM)


def K(h):                                         # 3 c H0 / (8 pi G m_p), in pc cm^-3
    return 3 * C_CM * h * 100e5 / 3.0856775814913673e24 / (8 * pi * G_CGS * MP) / PC


# Macquart et al. 2020 cosmic DM distribution: p(D) ~ D^-3 exp(-(D^-3 - C0)^2 / (18 s^2)), <D> = 1
DG = np.linspace(0.01, 6, 3000)
def shape(s):
    def mean_minus1(C0):
        p = DG ** -3 * np.exp(-(DG ** -3 - C0) ** 2 / (18 * s * s)); return np.trapz(p * DG, DG) / np.trapz(p, DG) - 1
    lo, hi = -50.0, 50.0
    for _ in range(80):
        mid = (lo + hi) / 2
        if mean_minus1(mid) > 0: lo = mid
        else: hi = mid
    p = DG ** -3 * np.exp(-(DG ** -3 - mid) ** 2 / (18 * s * s)); return p / np.trapz(p, DG)


def setup(h=0.687, obh2=0.02166, fd=0.84, halo=50.0, F=0.32, chi_new=1.0):
    sel = (ALL[:, 0] > 0.015) & (ALL[:, 2] < 150)
    z, dmo, dmi = ALL[sel].T
    ex = dmo - dmi - halo
    Ob = obh2 / h ** 2; k = K(h)
    I_old = np.array([quad(lambda t: (1 + t) / E(t), 0, zz)[0] for zz in z])
    I_new = np.array([quad(lambda t: 1 / ((1 + t) ** 2 * E(t)), 0, zz)[0] for zz in z])
    old = k * fd * Ob * 0.875 * I_old; new1 = k * chi_new * I_new          # new1: per unit Omega_new
    shp = [shape(F / sqrt(zz)) for zz in z]
    return dict(z=z, ex=ex, old=old, new1=new1, shp=shp, n=len(z))


def neglogL(par, S, Onew):
    mu, sg = par
    if sg <= 0.05 or sg > 3: return 1e12
    tot = 0.0
    for i in range(S['n']):
        z, ex = S['z'][i], S['ex'][i]
        mean = S['old'][i] + Onew * S['new1'][i]
        if ex <= 1:
            tot += 50; continue
        D = np.linspace(0, ex, 600)[1:-1]
        pc = np.interp(D / mean, DG, S['shp'][i], left=0, right=0) / mean
        x = (ex - D) * (1 + z)
        ph = np.exp(-(np.log(x) - mu) ** 2 / (2 * sg * sg)) / (x * sg * sqrt(2 * pi)) * (1 + z)
        L = np.trapz(pc * ph, D)
        tot -= np.log(max(L, 1e-300))
    return tot


def profile(S, Onew, start=(4.8, 0.8)):
    r = minimize(neglogL, start, args=(S, Onew), method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-4))
    return 2 * r.fun, r.x


def run(label, main=False, **kw):
    S = setup(**kw)
    grid = np.concatenate([np.arange(0, 0.05, 0.0025), np.arange(0.05, 0.21, 0.01)])
    vals = []; st = (4.8, 0.8)
    for o in grid:
        v, st = profile(S, o, st); vals.append(v)
    vals = np.array(vals); j = int(np.argmin(vals)); best = grid[j]
    up = None
    for a, b, va, vb in zip(grid[:-1], grid[1:], vals[:-1] - vals[j], vals[1:] - vals[j]):
        if a >= best and va <= 2.71 < vb:
            up = a + (2.71 - va) * (b - a) / (vb - va); break
    v07, _ = profile(S, 0.70, st)
    _, pb = profile(S, best)
    print(f'{"MAIN  " if main else ""}{label}: {S["n"]} FRBs; best Omega_new = {best:.4f}; 95% upper limit = '
          f'{"> 0.2" if up is None else f"{up:.4f}"}; host mu = {pb[0]:.2f} (median {np.exp(pb[0]):.0f}), sigma = {pb[1]:.2f}; '
          f'Omega_new = 0.70: d(-2lnL) = {v07 - vals[j]:+.0f}')
    if main:
        print(f'   criterion (upper limit < 0.35): {"PASS" if up is not None and up < 0.35 else "FAIL"}')
    return up


run('h = 0.687, Ob h2 = 0.02166, f_d = 0.84, halo 50, F = 0.32, chi_new = 1', main=True)
print('\ncomparison (not counted):')
run('h = 0.7354', h=0.7354)
run('Ob h2 = 0.02235', obh2=0.02235)
run('f_d = 0.70', fd=0.70)
run('f_d = 0.90', fd=0.90)
run('halo 30', halo=30.0)
run('halo 80', halo=80.0)
run('F = 0.2', F=0.2)
run('F = 0.5', F=0.5)
run('chi_new = 0.875', chi_new=0.875)
