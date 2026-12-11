"""External count from each galaxy's environment (Chae et al. 2021, Table 3) in law E at the derived factor n. R-218.
Rules: env_rules_2026-12-11.md. usage: python -P -E -X utf8 env_count.py <SPARC dir> <path to RCLSSr1.tex>"""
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
ROWS = []
for s in data_lines(f'{d}/MassModels_Lelli2016c.mrt'):
    t = s.split(); assert len(t) == 10, s
    ROWS.append((t[0],) + tuple(float(x) for x in t[2:8]))
UPS = 0.5 * 10**np.linspace(np.log10(0.2 / 0.5), np.log10(1.0 / 0.5), 71)
PRIOR = ((np.log10(UPS) - np.log10(0.5)) / 0.1)**2
def sq(x): return x * np.abs(x)
def a_E(aN, a0, gx=0.0):
    lo = np.log(aN); hi = np.log(aN + np.sqrt(aN * a0) + a0)
    for _ in range(70):
        mid = 0.5 * (lo + hi); a = np.exp(mid)
        f = a * (-np.expm1(-(a + gx) / a0)) - aN
        lo = np.where(f < 0, mid, lo); hi = np.where(f < 0, hi, mid)
    return np.exp(0.5 * (lo + hi))


import re
ENV = {}
for line in open(sys.argv[2], encoding='utf-8').read().splitlines():
    m = re.match(r'\s*([A-Za-z0-9\-\+]+)\s*&\s*\$\s*(-?\d+\.\d+)\s*\\pm\s*(\d+\.\d+)\s*\$\s*&\s*\$\s*(-?\d+\.\d+)\s*\\pm\s*(\d+\.\d+)\s*\$\s*\\\\', line)
    if m: ENV[m.group(1)] = (float(m.group(2)), float(m.group(4)))
assert len(ENV) == 109, len(ENV)
P = [r for r in ROWS if T1[r[0]]['Q'] <= 2 and T1[r[0]]['Inc'] >= 30.0 and r[2] > 0 and r[1] > 0 and r[3] / r[2] < 0.1]
allg = sorted({r[0] for r in P}); print(f'selection: {len(allg)} galaxies; in Table 3: {sum(g in ENV for g in allg)}; Table 3 not in selection: {len([g for g in ENV if g not in allg])}')
P = sorted([r for r in P if r[0] in ENV], key=lambda r: r[0])
gal = np.array([r[0] for r in P]); R, V, eV, Vg, Vd, Vb = (np.array([r[i] for r in P]) for i in range(1, 7))
starts = np.r_[0, np.where(gal[1:] != gal[:-1])[0] + 1]; N, NG = len(R), len(starts)
gbar = np.maximum((sq(Vg)[:, None] + UPS[None, :] * (sq(Vd) + 1.4 * sq(Vb))[:, None]) * KMS**2 / (R[:, None] * KPC), 1e-14)
ASTAR = C * 0.735 * 100 * KMS / (1e3 * KPC); A0REF = 1.2e-10
def total(n, gx):
    a = a_E(gbar, ASTAR / n, gx[:, None] if np.ndim(gx) else gx); Vm = np.sqrt(a * R[:, None] * KPC) / KMS
    G = np.add.reduceat(((V[:, None] - Vm) / eV[:, None])**2, starts, axis=0) + PRIOR[None, :]
    return G.min(axis=1).sum()
def nmin(gx):
    ns = 10**np.linspace(np.log10(1.0), np.log10(12.0), 41); c2 = np.array([total(n, gx) for n in ns])
    i = min(max(int(np.argmin(c2)), 1), len(ns) - 2); x = np.log(ns[i - 1:i + 2]); A = np.polyfit(x, c2[i - 1:i + 2], 2)
    n = float(np.exp(-A[1] / (2 * A[0]))); return n, min(total(n, gx), c2.min())
def boost(gN, a0):  # field of the environment itself under law E: a(1 - exp(-a/a0)) = gN
    return a_E(np.asarray(gN, float), a0)
n0, c0 = nmin(0.0); nu = c0 / (N - NG - 1)
print(f'subsample: {N} points, {NG} galaxies; baseline (no external count): n_min = {n0:.3f}, chi2_nu = {nu:.2f}, Delta(2pi) = {(total(2 * np.pi, 0.0) - c0) / nu:.1f}')
lg = {'max': np.array([ENV[g][0] for g in gal]), 'no': np.array([ENV[g][1] for g in gal])}; lg['mid'] = 0.5 * (lg['max'] + lg['no'])
D = lambda n, gx: (total(n, gx) - c0) / nu
res = {}
for kind in ('E', 'N'):
    for cl in ('max', 'mid', 'no'):
        gN = 10**lg[cl] * A0REF
        gx = boost(gN, ASTAR / 6.0) if kind == 'E' else gN
        nm, cm = nmin(gx); res[(kind, cl)] = gx
        print(f'  env {kind} {cl:3s}: median external count {np.median(gx[starts]):.2e} m/s^2; Delta6 = {D(6.0, gx):8.1f}, Delta2pi = {D(2 * np.pi, gx):8.1f}; n_min = {nm:.3f} (Delta {(cm - c0) / nu:8.1f})')
print('uniform external count at n = 6 on this subsample:')
GU = [1e-12, 2e-12, 3e-12, 5e-12, 1e-11, 2e-11]; DU = [D(6.0, g) for g in GU]
for g, d in zip(GU, DU): print(f'  uniform {g:.0e}: Delta6 = {d:8.1f}')
print('does the per-galaxy order carry information? env (E) vs uniform with the same median, n = 6:')
for cl in ('max', 'mid', 'no'):
    gx = res[('E', cl)]; gm = float(np.median(gx[starts])); dd = D(6.0, gx) - D(6.0, gm)
    print(f'  E {cl:3s}: env - uniform(median {gm:.2e}) = {dd:+.1f} -> {"env better" if dd < -25 else "uniform better" if dd > 25 else "not distinguished"}')
print('scale test, E mid times s at n = 6:')
for sc in (0.1, 0.3, 1.0, 3.0, 10.0): print(f'  s = {sc:4.1f}: Delta6 = {D(6.0, sc * res[("E", "mid")]):8.1f}')
