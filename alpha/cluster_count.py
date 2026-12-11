"""Clusters (X-COP) under law E: deficit without доматерия, required доматерия, cosmic-share prediction. R-219.
Rules: cluster_rules_2026-12-11.md. usage: python -P -E -X utf8 cluster_count.py <xcop dir>"""
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fits_min

d = sys.argv[1]
G = 6.674e-11; MSUN = 1.989e30; KPC = 3.0857e19; C = 2.99792458e8
ASTAR = C * 0.735 * 100e3 / (1e3 * KPC)
COSMIC = 0.256 / 0.0405
RADII = [0.1, 0.2, 0.5, 1.0, 1.5]

def solve_E(aN, a0, gx=0.0):
    aN = np.asarray(aN, float); lo = np.log(aN); hi = np.log(aN + np.sqrt(aN * a0) + a0 + gx)
    for _ in range(100):
        mid = 0.5 * (lo + hi); a = np.exp(mid); f = a * (-np.expm1(-(a + gx) / a0)) - aN
        lo = np.where(f < 0, mid, lo); hi = np.where(f < 0, hi, mid)
    return np.exp(0.5 * (lo + hi))
def interp(x, xs, ys):
    xs = np.asarray(xs, float); ys = np.asarray(ys, float); ok = (xs > 0) & (ys > 0)
    xs, ys = xs[ok], ys[ok]; o = np.argsort(xs); xs, ys = xs[o], ys[o]
    if x < xs[0] or x > xs[-1]: return np.nan
    return float(np.exp(np.interp(np.log(x), np.log(xs), np.log(ys))))

clusters = sorted(c for c in os.listdir(d) if os.path.isdir(os.path.join(d, c)))
rows = []
for c in clusters:
    h = fits_min.read(f'{d}/{c}/{c}_hydro_mass.fits')[1]; r500 = float(h['header']['R500']); hc = h['columns']
    gtab = fits_min.read(f'{d}/{c}/{c}_fgas_profile.fits')[1]['columns']
    sf = f'{d}/{c}/{c}_mstar.fits'; st = fits_min.read(sf)[2]['columns'] if os.path.exists(sf) else None
    for x in RADII:
        r = x * r500
        mh = interp(r, hc['RADIUS'], hc['M_FORW'])
        mh_med = np.nanmedian([interp(r, hc['RADIUS'], hc[k]) for k in ('M_FORW', 'M_NFW', 'M_EIN', 'M_ISO', 'M_BUR')])
        mg = interp(x, gtab['RADIUS'], gtab['MGAS'])
        ms = interp(r, st['RADIUS'], st['MSTAR']) if st is not None else np.nan
        rows.append((c, x, r, mh, mh_med, mg, ms))
print(f'{len(clusters)} clusters; with stars: {sum(os.path.exists(f"{d}/{c}/{c}_mstar.fits") for c in clusters)}')

def analyse(n, gx, use_stars, mass_col, label):
    a0 = ASTAR / n; out = {}
    for x in RADII:
        R = [(r, mh if mass_col == 'FORW' else mmed, mg + (ms if use_stars else 0.0)) for c, xx, r, mh, mmed, mg, ms in rows
             if xx == x and np.isfinite(mg) and (np.isfinite(ms) or not use_stars) and np.isfinite(mh if mass_col == 'FORW' else mmed)]
        if len(R) < 3: continue
        r = np.array([t[0] for t in R]) * KPC; mhse = np.array([t[1] for t in R]) * MSUN; mbar = np.array([t[2] for t in R]) * MSUN
        gobs = G * mhse / r**2; gbar = G * mbar / r**2
        apred = solve_E(gbar, a0, gx); ratio = gobs / apred
        f_req = {}
        for b in (0.0, 0.3):
            go = gobs / (1 - b); aNreq = go * (-np.expm1(-(go + gx) / a0)); f_req[b] = aNreq * r**2 / G / mbar - 1
        fN = mhse / mbar - 1
        cos = solve_E((1 + COSMIC) * gbar, a0, gx) / gobs
        out[x] = (len(R), np.median(gobs / a0), np.median(ratio), np.median(f_req[0.0]), np.median(f_req[0.3]), np.median(fN), np.median(cos), np.median(mbar / mhse))
    print(f'{label}:')
    print('   r/R500   N   x_obs  gobs/a_pred(no dm)  f_req(b=0)  f_req(b=0.3)  f_Newton  a_pred(cosmic)/gobs  M_bar/M_HSE')
    for x, v in out.items():
        print(f'   {x:5.2f}  {v[0]:3d}  {v[1]:6.3f}  {v[2]:10.2f}  {v[3]:14.2f}  {v[4]:11.2f}  {v[5]:9.2f}  {v[6]:12.2f}  {v[7]:16.3f}')
    return out

main = analyse(6.0, 0.0, True, 'FORW', 'MAIN: n = 6, no external count, gas + stars, M_FORW')
analyse(2 * np.pi, 0.0, True, 'FORW', 'n = 2pi')
analyse(6.0, 5e-12, True, 'FORW', 'n = 6, external count 5e-12')
analyse(6.0, 0.0, True, 'MED', 'n = 6, median of five hydrostatic methods')
analyse(6.0, 0.0, False, 'FORW', 'n = 6, gas only (12 clusters)')
print('verdicts (main, median over clusters with stars):')
for x in (1.0, 1.5):
    if x not in main: print(f'  {x} R500: not enough clusters'); continue
    f0, f3, rat = main[x][3], main[x][4], main[x][2]
    v = 'passes' if 0.8 * f0 <= COSMIC <= 1.2 * f3 else ('too much' if COSMIC > 1.2 * f3 else 'too little')
    print(f'  {x} R500: cosmic share {COSMIC:.2f} vs f_req {f0:.2f}..{f3:.2f} -> {v}; no доматерия: gobs/a_pred = {rat:.2f} -> {"fails" if rat > 1.3 else "passes"}')
