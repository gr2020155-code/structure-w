"""Factor a*/a0: 6 (discrete ring of neighbours, Euler) vs 2pi (continuous path), with systematic variants. R-214.
Rules: path_rules_2026-12-11.md. usage: python -P -E -X utf8 path_six.py <SPARC dir>"""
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
def a_E(aN, a0):
    lo = np.log(aN); hi = np.log(aN + np.sqrt(aN * a0) + a0)
    for _ in range(70):
        mid = 0.5 * (lo + hi); a = np.exp(mid)
        f = a * (-np.expm1(-a / a0)) - aN
        lo = np.where(f < 0, mid, lo); hi = np.where(f < 0, hi, mid)
    return np.exp(0.5 * (lo + hi))

def setup(inc_min=30.0, qmax=2, bul=1.4, gas=1.0, floor=0.0, prior=True, scale='73'):
    P = [r for r in ROWS if T1[r[0]]['Q'] <= qmax and T1[r[0]]['Inc'] >= inc_min and r[2] > 0 and r[1] > 0 and r[3] / r[2] < 0.1]
    P.sort(key=lambda r: r[0])
    gal = np.array([r[0] for r in P]); R, V, eV, Vg, Vd, Vb = (np.array([r[i] for r in P]) for i in range(1, 7))
    fD = np.array([T1[g]['fD'] for g in gal])
    sc, h = {'73': (1.0, 0.735), '68.5': (73 / 68.5, 0.685)}[scale]
    f = np.where(fD == 1, sc, 1.0)
    eff = np.sqrt(eV**2 + (floor * V)**2)
    starts = np.r_[0, np.where(gal[1:] != gal[:-1])[0] + 1]
    gbar = (gas * sq(Vg)[:, None] + UPS[None, :] * (sq(Vd) + bul * sq(Vb))[:, None]) * KMS**2 / (R[:, None] * KPC)
    gbar = np.maximum(gbar, 1e-14)
    astar = C * h * 100 * KMS / (1e3 * KPC)
    pr = PRIOR[None, :] if prior else 0.0
    def total(k):
        a = a_E(gbar, astar / k); Vm = np.sqrt(a * (R * f)[:, None] * KPC) / KMS
        G = np.add.reduceat(((V[:, None] - Vm) / eff[:, None])**2, starts, axis=0) + pr
        return G.min(axis=1).sum()
    return total, len(R), len(starts)

VARIANTS = {'O main': {}, 'B bulge=disk': dict(bul=1.0), 'G gas x1.4/1.33': dict(gas=1.4 / 1.33), 'N inc>=45': dict(inc_min=45.0),
            'K Q=1': dict(qmax=1), 'Sh floor 3%': dict(floor=0.03), 'S no prior': dict(prior=False), 'R scale 68.5': dict(scale='68.5')}
ks = 10**np.linspace(np.log10(5.0), np.log10(7.5), 42)
rows = []
for name, kw in VARIANTS.items():
    total, N, NG = setup(**kw)
    c2 = np.array([total(k) for k in ks]); i = int(np.argmin(c2)); i = min(max(i, 1), len(ks) - 2)
    x = np.log(ks[i - 1:i + 2]); y = c2[i - 1:i + 2]; A = np.polyfit(x, y, 2); kmin = float(np.exp(-A[1] / (2 * A[0])))
    c2min = min(total(kmin), c2.min()); nu = c2min / (N - NG - 1)
    d6 = (total(6.0) - c2min) / nu; d2p = (total(2 * np.pi) - c2min) / nu
    rows.append((name, kmin, d6, d2p))
    print(f'{name:16s}: {N} points, {NG} galaxies; k_min = {kmin:.3f}, chi2_nu = {nu:.2f}; Delta(6) = {d6:.1f}, Delta(2pi) = {d2p:.1f}, diff (2pi-6) = {d2p - d6:+.1f}')
km = [r[1] for r in rows]
print(f'k_min across variants: {min(km):.3f}..{max(km):.3f}')
if all(r[3] - r[2] > 10 for r in rows): v = '6 preferred over 2pi'
elif all(r[2] - r[3] > 10 for r in rows): v = '2pi preferred over 6'
else: v = 'not distinguished by the data'
print(f'verdict: {v}')
