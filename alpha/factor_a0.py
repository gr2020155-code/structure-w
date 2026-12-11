"""Where does a*/a0 come from: a0 of form E with systematics (distance scale, Upsilon, gas-dominated points, bootstrap). R-212.
Rules: factor_rules_2026-12-11.md. usage: python -P -E -X utf8 factor_a0.py <SPARC dir>"""
import sys
import numpy as np
from scipy.optimize import minimize_scalar

d = sys.argv[1]
KPC = 3.0857e19; KMS = 1e3; C = 2.99792458e8
rng = np.random.default_rng(20261211)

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
    P.append((g, R, V, Vg, Vd, Vb, T1[g]['fD']))
gal = np.array([p[0] for p in P]); R, V, Vg, Vd, Vb, fD = (np.array([p[i] for p in P], dtype=float) for i in range(1, 7))
def sq(x): return x * np.abs(x)
def arrays(ud, scale):  # scale f for Hubble-flow galaxies: R*f, V_bar components^2*f -> g_bar unchanged, g_obs/f
    f = np.where(fD == 1, scale, 1.0)
    gbar = (sq(Vg) + ud * sq(Vd) + 1.4 * ud * sq(Vb)) * f * KMS**2 / (R * f * KPC)
    gobs = (V * KMS)**2 / (R * f * KPC)
    return gbar, gobs
gas_frac = sq(Vg) / (sq(Vg) + 0.5 * sq(Vd) + 0.7 * sq(Vb))

def a_E(aN, a0):
    lo = np.log(aN); hi = np.log(aN + np.sqrt(aN * a0) + a0)
    for _ in range(80):
        mid = 0.5 * (lo + hi); a = np.exp(mid)
        f = a * (-np.expm1(-a / a0)) - aN
        lo = np.where(f < 0, mid, lo); hi = np.where(f < 0, hi, mid)
    return np.exp(0.5 * (lo + hi))
def rms(gb, go, a0): return np.sqrt(np.mean((np.log10(go) - np.log10(a_E(gb, a0)))**2))
def fit(gb, go):
    r = minimize_scalar(lambda x: rms(gb, go, 10**x), bounds=(-11.0, -9.0), method='bounded', options=dict(xatol=1e-4)); return 10**r.x, r.fun
def interval(gb, go, a0, r0, tol=0.01):
    xs = np.linspace(np.log10(a0) - 0.6, np.log10(a0) + 0.6, 241); ok = [x for x in xs if rms(gb, go, 10**x) <= r0 + tol]
    return 10**min(ok), 10**max(ok)
scales = {'73': (1.0, 0.735), '68.5': (73 / 68.5, 0.685)}
union = []
for sname, (scale, h) in scales.items():
    astar = C * h * 100 * KMS / (1e3 * KPC)
    print(f'scale ({sname}): a* = c*H0(h={h}) = {astar:.3e} m/s^2')
    for ud in (0.4, 0.5, 0.6):
        gb, go = arrays(ud, scale); ok = gb > 0
        a0, r0 = fit(gb[ok], go[ok]); lo, hi = interval(gb[ok], go[ok], a0, r0)
        union += [astar / hi, astar / lo]
        print(f'  V1 Ups_d {ud}: a0 = {a0:.3e}, rms {r0:.4f}; a0 range {lo:.3e}..{hi:.3e}; a*/a0 = {astar / a0:.2f} ({astar / hi:.2f}..{astar / lo:.2f})')
    best = None
    for ud in np.arange(0.20, 0.801, 0.02):
        gb, go = arrays(ud, scale); ok = gb > 0; a0, r0 = fit(gb[ok], go[ok])
        if best is None or r0 < best[2]: best = (ud, a0, r0)
    print(f'  V2 joint: Ups_d = {best[0]:.2f}, a0 = {best[1]:.3e}, rms {best[2]:.4f}; a*/a0 = {astar / best[1]:.2f}')
    gb, go = arrays(0.5, scale); m = (gas_frac >= 0.7) & (gb > 0)
    a0, r0 = fit(gb[m], go[m]); lo, hi = interval(gb[m], go[m], a0, r0); union += [astar / hi, astar / lo]
    print(f'  V3 gas >= 70 %: {m.sum()} points, {len(set(gal[m]))} galaxies; a0 = {a0:.3e}, rms {r0:.4f}; a*/a0 = {astar / a0:.2f} ({astar / hi:.2f}..{astar / lo:.2f})')
gb, go = arrays(0.5, 1.0); names = sorted(set(gal)); idx = {n: np.where(gal == n)[0] for n in names}; bs = []
for _ in range(300):
    pick = np.concatenate([idx[n] for n in rng.choice(names, len(names))]); bs.append(fit(gb[pick], go[pick])[0])
astar73 = C * 0.735 * 100 * KMS / (1e3 * KPC)
print(f'V4 bootstrap (73, Ups 0.5, 300): a0 16-84 % {np.percentile(bs, 16):.3e}..{np.percentile(bs, 84):.3e}; a*/a0 {astar73 / np.percentile(bs, 84):.2f}..{astar73 / np.percentile(bs, 16):.2f}')
U = (min(union), max(union))
print(f'union interval a*/a0: {U[0]:.2f}..{U[1]:.2f}')
for name, k in (('K3 (per cell)', 3.0), ('2pi (no derivation)', 2 * np.pi)):
    print(f'  {name} = {k:.3f}: {"consistent" if U[0] <= k <= U[1] else "outside"}')
