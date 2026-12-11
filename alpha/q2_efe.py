"""Galactic external-field quadrupole Q2 at the Sun for law E (V-547), QUMOND approximation, two ways of counting acts. R-215.
Rules: q2_rules_2026-12-11.md. usage: python -X utf8 q2_efe.py"""
import numpy as np

GM = 1.32712e20; AU = 1.495979e11

def nu_E(y):  # a(1 - exp(-a)) = y (units of a0), nu = a/y
    y = np.asarray(y, float); lo = np.log(y); hi = np.log(y + np.sqrt(y) + 1.0)
    for _ in range(80):
        mid = 0.5 * (lo + hi); a = np.exp(mid); f = a * (-np.expm1(-a)) - y
        lo = np.where(f < 0, mid, lo); hi = np.where(f < 0, hi, mid)
    return np.exp(0.5 * (lo + hi)) / y
def nu_S(y): return 0.5 + np.sqrt(0.25 + 1.0 / y)
def dnu(nu, y, h=1e-5): return (nu(y * (1 + h)) - nu(y * (1 - h))) / (2 * h * y)

def Q2(nu, a0, ge, rmin=10, rmax=1e8, nr=1200, nmu=200, mode='V'):
    lr = np.linspace(np.log(rmin * AU), np.log(rmax * AU), nr); r = np.exp(lr)
    mu, w = np.polynomial.legendre.leggauss(nmu)
    R, M = np.meshgrid(r, mu, indexing='ij')
    gs = GM / R**2                               # magnitude of the Sun's field, pointing to -x_hat
    gx_r = -gs + ge * M                          # radial component of g_N
    gx_t = -ge * np.sqrt(1 - M**2)               # theta component (z_hat = cos r_hat - sin theta_hat)
    gN = np.sqrt(gx_r**2 + gx_t**2)
    if mode == 'V':
        y = gN / a0
        gJg = (GM / R**3) * (3 * gx_r**2 - gN**2)  # g^T J g, J = GM (3 xx - r^2 I)/r^5
        divF = dnu(nu, y) / a0 * gJg / gN
    else:  # 'S': x from the sum of magnitudes, spherical around the Sun
        y = (gs + ge) / a0; dy_dr = (-2 * gs / R) / a0
        divF = dnu(nu, y) * dy_dr * gx_r          # grad(nu) . g_N, div g_N = 0 outside the Sun
    integrand = divF * (3 * M**2 - 1)           # Q_zz = 1/2 * int int divF (3 mu^2 - 1) dln r dmu
    Qzz = 0.5 * np.sum(np.trapezoid(integrand, lr, axis=0) * w)
    return 1.5 * Qzz

print('checks:')
print(f'  ge = 0, E, V: Q2 = {Q2(nu_E, 1.18e-10, 1e-30):.3e}')
for kw in ({}, dict(rmax=1e7), dict(nr=2400, nmu=400)):
    print(f'  convergence E, V, a0 1.18, ge 2.1, {kw or "base"}: Q2 = {Q2(nu_E, 1.18e-10, 2.1e-10, **kw):.4e} s^-2')
print('results (s^-2):')
for name, nu in (('E (W law)', nu_E), ('simple (check)', nu_S)):
    for a0 in (1.10e-10, 1.18e-10):
        vals = [Q2(nu, a0, ge) for ge in (1.9e-10, 2.1e-10, 2.3e-10)]
        print(f'  {name:15s} V, a0 = {a0:.2e}: ge 1.9/2.1/2.3e-10 -> ' + ', '.join(f'{v:.3e}' for v in vals))
for a0 in (1.10e-10, 1.18e-10):
    vals = [Q2(nu_E, a0, ge, mode='S') for ge in (1.9e-10, 2.1e-10, 2.3e-10)]
    print(f'  E (W law)       S, a0 = {a0:.2e}: ge 1.9/2.1/2.3e-10 -> ' + ', '.join(f'{v:.3e}' for v in vals))
def verdict(q): return 'passes' if abs(q) < 5.2e-27 else 'fails' if abs(q) > 9e-27 else 'borderline'
qV = Q2(nu_E, 1.18e-10, 2.1e-10); qS = Q2(nu_E, 1.18e-10, 2.1e-10, mode='S')
print(f'verdict (a0 1.18e-10, ge 2.1e-10): V {qV:.3e} {verdict(qV)}; S {qS:.3e} {verdict(qS)}')
