"""Is condition U broken on the largest relic scales? (R-165)
Rules: u_lowl_rules_2026-11-30.md (committed before the run). Data: planck_lowl_tt_data.txt (D-101).
usage: python -P -E -X utf8 u_lowl.py <planck_lowl_tt_data.txt>"""
import sys
import numpy as np
import camb
from scipy.stats import chi2 as chi2dist

d = np.array([[float(x) for x in l.split(',')] for l in open(sys.argv[1], encoding='utf-8') if l[0].isdigit()])
ell, Dd, lo, hi = d.T
H, OBH2, OMT, TAU, AS, NS = 0.6867, 0.02235, 0.297, 0.054, 2.087e-9, 0.9711
cH = 299792.458 / (100 * H)                      # c/H0 in Mpc
DSTAR = 3.198 * cH
GLY = 306.601                                     # Mpc per Gly (1 Gly = 306.6 Mpc)


def model(eps=None):
    p = camb.CAMBparams()
    p.set_cosmology(H0=100 * H, ombh2=OBH2, omch2=OMT * H * H - OBH2, mnu=0.0, nnu=3.046, tau=TAU)
    p.set_for_lmax(200, lens_potential_accuracy=0)
    if eps is None:
        p.InitPower.set_params(As=AS, ns=NS)
    else:
        # fixed fine table (CAMB's adaptive set_initial_power_function failed on the sharp cut in the first run, 30.11;
        # technical change only, the rules are unchanged)
        k = np.logspace(-6, 2, 20000)
        p.set_initial_power_table(k, AS * (k / 0.05) ** (NS - 1) * np.maximum(1 - eps(k), 1e-12))
    D = camb.get_results(p).get_cmb_power_spectra(p, CMB_unit='muK')['total'][:, 0]
    return D[ell.astype(int)]


def chi_asym(M):
    e = np.where(M < Dd, lo, hi)
    return float(np.sum(((Dd - M) / e) ** 2))


def chi_cv(M):
    x = Dd / M
    return float(np.sum((2 * ell + 1) * (x - np.log(x) - 1)))


def law(n, L):
    if n == 'cut':
        return lambda k: np.where(2 * np.pi / k >= L, 1.0, 0.0)
    return lambda k: np.minimum(1.0, (2 * np.pi / k / L) ** n)


M0 = model()
c0, cv0 = chi_asym(M0), chi_cv(M0)
print(f'c/H0 = {cH:.1f} Mpc; D* = {DSTAR:.0f} Mpc = {DSTAR / GLY:.1f} Gly\n')
print(f'without breaking U: chi2 = {c0:.2f} / 28, probability {chi2dist.sf(c0, 28):.3g} -> '
      f'{"PASS" if chi2dist.sf(c0, 28) >= 0.05 else "FAIL"}; exact cosmic-variance chi2_eff = {cv0:.2f}')
print('   model D_l: ' + ', '.join(f'{int(l)}: {m:.0f} (data {x:.0f})' for l, m, x in zip(ell, M0, Dd)) + '\n')

LAWS = (1, 2, 3, 'cut')
print('MAIN: size of the whole from B (no free numbers)')
for lab, Lc in (('W1', 1.193), ('W2', 0.597)):
    L = Lc * cH
    for n in LAWS:
        M = model(law(n, L)); c = chi_asym(M); pr = chi2dist.sf(c, 28)
        verdict = 'PASS' if pr >= 0.05 else ('FAIL' if pr < 0.001 else 'undecided')
        print(f'   {lab} (L = {Lc} c/H0 = {L / GLY:.1f} Gly = {L / DSTAR:.3f} D*), law {n}: chi2 = {c:.1f} / 28, '
              f'probability {pr:.3g} -> {verdict}; d(chi2) vs no-break {c - c0:+.1f}; D_2..5 = '
              + ', '.join(f'{m:.0f}' for m in M[:4]))

print('\ncomparison (not counted): scan of L/D*; reading by data, to be explained from positions')
grid = (0.4, 0.6, 0.8, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 7.0, 10.0, 15.0, 20.0, 40.0)
for n in LAWS:
    rows = []
    for g in grid:
        M = model(law(n, g * DSTAR)); rows.append((chi_asym(M) - c0, chi_cv(M) - cv0, g))
    best = min(rows)
    print(f'   law {n}: ' + '; '.join(f'{g}: {a:+.1f}' for a, b, g in rows))
    print(f'      best L = {best[2]} D* = {best[2] * DSTAR / GLY:.0f} Gly: d(chi2) = {best[0]:+.2f}, exact CV d = {best[1]:+.2f}; '
          f'repeat limit (cubic torus) 1.94 D* -> {"allowed" if best[2] >= 1.94 else "excluded by D-94"}')
