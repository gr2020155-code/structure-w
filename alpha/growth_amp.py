"""Does the constant share (~0.7) cluster? f*sigma8 with the amplitude fixed by the relic (R-162).
Rules: growth_amp_rules_2026-11-29.md (committed before the run, a8d65e1). sigma8(S) from CAMB with the R-141 best fit;
sigma8(C) = sigma8(S) * D_C(1)/D_S(1), growth equation as in R-161 (bridge). Data: fs8_sdss_data.txt (D-98).
usage: python -P -E -X utf8 growth_amp.py <fs8_sdss_data.txt>"""
import sys
import numpy as np
import camb
from scipy.integrate import solve_ivp
from scipy.stats import chi2 as chi2dist

d = np.array([[float(x) for x in l.split(',')] for l in open(sys.argv[1], encoding='utf-8') if l[0].isdigit()])
zd, fs, er = d.T
H, OBH2, OMT, TAU, AS, NS = 0.6867, 0.02235, 0.297, 0.054, 2.087e-9, 0.9711

p = camb.CAMBparams()
p.set_cosmology(H0=100 * H, ombh2=OBH2, omch2=OMT * H * H - OBH2, mnu=0.0, nnu=3.046, tau=TAU)
p.InitPower.set_params(As=AS, ns=NS); p.set_matter_power(redshifts=[0.0], kmax=10.0)
p.NonLinear = camb.model.NonLinear_none
s8S = float(camb.get_results(p).get_sigma8_0())

OR = 4.573e-5; OM = OMT; OB = 1 - OR - OM
E2 = lambda a: OR * a ** -4 + OM * a ** -3 + OB
dlnE = lambda a: 0.5 * (-4 * OR * a ** -4 - 3 * OM * a ** -3) / E2(a)


def growth(branch):
    def rhs(x, y):
        a = np.exp(x); ocl = (OM * a ** -3 + (OB if branch == 'C' else 0)) / E2(a)
        return [y[1], -(2 + dlnE(a)) * y[1] + 1.5 * ocl * y[0]]
    s = solve_ivp(rhs, (np.log(0.01), 0), [0.01, 0.01], rtol=1e-10, atol=1e-14, dense_output=True)
    return s


gS, gC = growth('S'), growth('C')
ratio = gC.y[0, -1] / gS.y[0, -1]
print(f'CAMB (R-141 best fit): sigma8(S) = {s8S:.4f}; D_C(1)/D_S(1) = {ratio:.4f} -> sigma8(C) = {s8S * ratio:.4f}\n')
for name, g, s8 in (('S: 0.7 smooth (point-circles)', gS, s8S), ('C: 0.7 clusters (pre-matter)', gC, s8S * ratio)):
    D1 = g.y[0, -1]
    t = []
    for z in zd:
        y = g.sol(-np.log1p(z)); t.append(y[1] / D1)          # f*D/D(1) = (dD/dlna)/D(1)
    model = s8 * np.array(t); c2 = float(np.sum(((fs - model) / er) ** 2)); pr = chi2dist.sf(c2, len(zd))
    print(f'{name}: sigma8 = {s8:.3f}; chi2 = {c2:.2f} / {len(zd)} (no free numbers), probability {pr:.3g} -> {"PASS" if pr >= 0.05 else "FAIL"}')
    print('   ' + ', '.join(f'z={z}: {m:.3f} (data {f}±{e})' for z, m, f, e in zip(zd, model, fs, er)))
