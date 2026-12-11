"""Far matter in the count of acts: law E with an external count g_ext added to x at the derived factor n (a0 = a*/n). R-217.
Rules: far_acts_rules_2026-12-11.md. usage: python -P -E -X utf8 far_acts.py <SPARC dir>"""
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

def setup():
    P = [r for r in ROWS if T1[r[0]]['Q'] <= 2 and T1[r[0]]['Inc'] >= 30.0 and r[2] > 0 and r[1] > 0 and r[3] / r[2] < 0.1]
    P.sort(key=lambda r: r[0])
    gal = np.array([r[0] for r in P]); R, V, eV, Vg, Vd, Vb = (np.array([r[i] for r in P]) for i in range(1, 7))
    starts = np.r_[0, np.where(gal[1:] != gal[:-1])[0] + 1]
    gbar = (sq(Vg)[:, None] + UPS[None, :] * (sq(Vd) + 1.4 * sq(Vb))[:, None]) * KMS**2 / (R[:, None] * KPC)
    gbar = np.maximum(gbar, 1e-14)
    astar = C * 0.735 * 100 * KMS / (1e3 * KPC)
    def total(n, gx):
        a = a_E(gbar, astar / n, gx); Vm = np.sqrt(a * R[:, None] * KPC) / KMS
        G = np.add.reduceat(((V[:, None] - Vm) / eV[:, None])**2, starts, axis=0) + PRIOR[None, :]
        return G.min(axis=1).sum()
    return total, len(R), len(starts)
total, N, NG = setup()
def nmin(gx):
    ns = 10**np.linspace(np.log10(0.3), np.log10(12.0), 61); c2 = np.array([total(n, gx) for n in ns])
    i = min(max(int(np.argmin(c2)), 1), len(ns) - 2); x = np.log(ns[i - 1:i + 2]); A = np.polyfit(x, c2[i - 1:i + 2], 2)
    n = float(np.exp(-A[1] / (2 * A[0]))); return n, min(total(n, gx), c2.min())
n0, c0 = nmin(0.0); nu = c0 / (N - NG - 1)
print(f'{N} points, {NG} galaxies; baseline g_ext = 0: n_min = {n0:.3f}, chi2_nu = {nu:.2f}')
GS = [0.0, 1e-12, 3e-12, 1e-11, 3e-11, 6e-11, 1e-10, 2.87e-10]; D6 = []
for gx in GS:
    nm, cm = nmin(gx); d6 = (total(6.0, gx) - c0) / nu; d2 = (total(2 * np.pi, gx) - c0) / nu; D6.append(d6)
    print(f'  g_ext = {gx:.2e}: Delta6 = {d6:10.1f}, Delta2pi = {d2:10.1f}; n_min = {nm:.3f} (Delta at n_min {(cm - c0) / nu:8.1f})')
full6 = D6[-1]; full2 = (total(2 * np.pi, GS[-1]) - c0) / nu
print(f'verdict full count (2.87e-10): {"rejected" if full6 > 25 and full2 > 25 else "not rejected"}')
lim = None
for (g1, d1), (g2, d2) in zip(zip(GS[1:], D6[1:]), zip(GS[2:], D6[2:])):
    if d1 <= 25 < d2: lim = 10**(np.log10(g1) + (25 - d1) / (d2 - d1) * (np.log10(g2) - np.log10(g1))); break
print(f'allowed external count at n = 6 (Delta6 <= 25): up to {lim:.2e} m/s^2' if lim else 'allowed external count: see table')
print(f'data ask for an external count (some Delta6 < -25): {"yes" if min(D6[1:]) < -25 else "no"}')
