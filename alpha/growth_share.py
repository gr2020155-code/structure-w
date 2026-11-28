"""Does the constant share (~0.7) cluster? Growth of structure f*sigma8(z), branches S (smooth) and C (clustering) (R-161).
Rules: growth_share_rules_2026-11-29.md (committed before the run, f4753ee). Data: fs8_sdss_data.txt (D-98).
usage: python -P -E -X utf8 growth_share.py <fs8_sdss_data.txt>"""
import sys
import numpy as np
from scipy.integrate import solve_ivp
from scipy.stats import chi2 as chi2dist

d = np.array([[float(x) for x in l.split(',')] for l in open(sys.argv[1], encoding='utf-8') if l[0].isdigit()])
zd, fs, er = d.T
OR, OM = 4.573e-5, 0.2973; OB = 1 - OR - OM


def E2(a):
    return OR * a ** -4 + OM * a ** -3 + OB


def dlnE_dlna(a):
    return 0.5 * (-4 * OR * a ** -4 - 3 * OM * a ** -3) / E2(a)


def growth(branch):
    def rhs(x, y):
        a = np.exp(x); dl, dp = y
        ocl = (OM * a ** -3 + (OB if branch == 'C' else 0)) / E2(a)
        return [dp, -(2 + dlnE_dlna(a)) * dp + 1.5 * ocl * dl]
    a0 = 0.01
    s = solve_ivp(rhs, (np.log(a0), 0), [a0, a0], rtol=1e-10, atol=1e-14, dense_output=True)
    def at(z):
        y = s.sol(-np.log1p(z)); return y[0], y[1] / y[0]
    D0, _ = at(0.0)
    return lambda z: (at(z)[0] / D0, at(z)[1])


for br, name in (('S', 'S: 0.7 smooth (point-circles)'), ('C', 'C: 0.7 clusters (pre-matter)')):
    g = growth(br)
    t = np.array([g(z)[0] * g(z)[1] for z in zd])        # f*D/D0 per unit sigma8
    w = 1 / er ** 2; s8 = np.sum(w * t * fs) / np.sum(w * t * t)
    c2 = float(np.sum(w * (fs - s8 * t) ** 2)); p = chi2dist.sf(c2, len(zd) - 1)
    print(f'{name}: sigma8 = {s8:.3f}; chi2 = {c2:.2f} / {len(zd) - 1}, probability {p:.3g} -> {"PASS" if p >= 0.05 else "FAIL"}')
    print('   f today = %.3f; model f*sigma8: ' % g(0)[1] + ', '.join(f'z={z}: {s8 * tt:.3f} (data {f}±{e})' for z, tt, f, e in zip(zd, t, fs, er)))
    no_q = zd < 1.0
    t2, f2, w2 = t[no_q], fs[no_q], w[no_q]; s82 = np.sum(w2 * t2 * f2) / np.sum(w2 * t2 * t2)
    c22 = float(np.sum(w2 * (f2 - s82 * t2) ** 2))
    print(f'   comparison without the quasar point (z = 1.48): chi2 = {c22:.2f} / {no_q.sum() - 1}, probability {chi2dist.sf(c22, no_q.sum() - 1):.3g}\n')
