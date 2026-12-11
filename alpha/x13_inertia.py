"""Extra inertia on light before decoupling: condition (A4) of V-540 (R-208). Rules: x13_inertia_rules_2026-12-11.md.
usage: python -P -E -X utf8 x13_inertia.py <dir with Planck binned spectra>"""
import sys
import numpy as np
import camb
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import chi2 as chi2dist

d = sys.argv[1]
DAT = {k: np.loadtxt(f'{d}/COM_PowerSpect_CMB-{k}-binned_{v}.txt') for k, v in (('TT', 'R3.01'), ('TE', 'R3.02'), ('EE', 'R3.02'))}
THETA100 = 1.0411; OM = 0.297; OBH2_0 = 0.02235; TAU = 0.054; LMAX = 2600; NNU = 3.046

def params(h, f, ns=0.965):
    ob = OBH2_0 * (1 + f); p = camb.CAMBparams()
    p.set_cosmology(H0=100 * h, ombh2=ob, omch2=OM * h * h - ob, mnu=0.0, nnu=NNU, tau=TAU)
    p.InitPower.set_params(As=2.1e-9, ns=ns); p.set_for_lmax(LMAX); p.NonLinear = camb.model.NonLinear_none
    return p
def derived(h, f):
    p = params(h, f); p.WantCls = False
    return camb.get_background(p).get_derived_params()
def theta100(h, f): return derived(h, f)['thetastar']
def spectra(h, f, ns):
    r = camb.get_results(params(h, f, ns)); return r.get_cmb_power_spectra(CMB_unit='muK', raw_cl=False)['total']
def model_bins(cl):
    out = {}
    for k, c in (('TT', 0), ('EE', 1), ('TE', 3)):
        ell = DAT[k][:, 0]; out[k] = np.interp(ell, np.arange(cl.shape[0]), cl[:, c])
    return out
def chi2_fit(h, f):
    def at(ns):
        mb = model_bins(spectra(h, f, ns))
        num = sum(np.sum(mb[k] * DAT[k][:, 1] / DAT[k][:, 2]**2) for k in DAT); den = sum(np.sum((mb[k] / DAT[k][:, 2])**2) for k in DAT)
        s = num / den
        parts = {k: float(np.sum(((DAT[k][:, 1] - s * mb[k]) / DAT[k][:, 2])**2)) for k in DAT}
        tail = DAT['TT'][:, 0] > 1000
        parts['TTtail'] = float(np.sum(((DAT['TT'][tail, 1] - s * mb['TT'][tail]) / DAT['TT'][tail, 2])**2)); parts['ntail'] = int(tail.sum())
        return sum(parts[k] for k in DAT), s, parts
    r = minimize_scalar(lambda ns: at(ns)[0], bounds=(0.85, 1.10), method='bounded', options=dict(xatol=1e-4))
    c, s, parts = at(r.x); return c, r.x, s * 2.1e-9, parts

print('Planck BestFit column, same diagonal errors: chi2 = %.1f' % sum(np.sum(((DAT[k][:, 1] - DAT[k][:, 4]) / DAT[k][:, 2])**2) for k in DAT))
NDOF = 215 - 2
hH = brentq(lambda h: theta100(h, 0.0) - THETA100, 0.45, 0.95, xtol=1e-5)
subs = [('H', hH, 0.0)]
for tag, h in (('I1', 0.7354), ('I2', 0.710)):
    t0 = theta100(h, 0.0); print(f'{tag}: h = {h:.4f}, f = 0: 100 theta* = {t0:.5f}')
    if t0 <= THETA100: print(f'   {tag}: no f >= 0 gives exact theta'); continue
    try: subs.append((tag, h, brentq(lambda x: theta100(h, x) - THETA100, 0.0, 3.0, xtol=1e-4)))
    except ValueError: print(f'   {tag}: no f in [0, 3] gives exact theta')
rd0 = derived(hH, 0.0)['rdrag']
for tag, h, f in subs:
    dp = derived(h, f); c, ns, As, parts = chi2_fit(h, f); p = chi2dist.sf(c, NDOF)
    print(f'{tag}: h = {h:.4f}, f = {f:+.4f}, Obh2 = {OBH2_0 * (1 + f):.5f}, Och2 = {OM * h * h - OBH2_0 * (1 + f):.5f}, '
          f'100 theta* = {dp["thetastar"]:.5f}, z* = {dp["zstar"]:.1f}, zdrag = {dp["zdrag"]:.1f}, '
          f'r_d = {dp["rdrag"]:.2f} Mpc ({dp["rdrag"] / rd0 - 1:+.2%} vs H), r_d*h = {dp["rdrag"] * h:.2f} Mpc; '
          f'best ns = {ns:.4f}, As = {As:.3e}; chi2 = {c:.1f} / {NDOF} (TT {parts["TT"]:.1f}, TE {parts["TE"]:.1f}, EE {parts["EE"]:.1f}; '
          f'TT tail l>1000 {parts["TTtail"]:.1f} / {parts["ntail"]}), prob {p:.2e} -> {"PASS" if p >= 0.05 else "FAIL"}', flush=True)
