# thermal.py — успевают ли фотоны прийти к тепловому спектру (правила: thermal_rules_2026-12-03.md, запись Р-173)
import numpy as np
from scipy.special import kn
from scipy.optimize import brentq
MeV_s = 1.5193e21            # 1 МэВ в 1/с
hbc3 = (197.327e-13)**3      # (МэВ см)^3
sT, c, al, me, MP = 6.6524587e-25, 2.99792458e10, 1/137.035999, 0.51099895, 1.220890e22
eta = 6.003e-10
def gstar(T):
    return np.interp(np.log10(T), [np.log10(0.02), np.log10(0.1)], [3.36, 10.75])
def g(T): return 1.66*np.sqrt(gstar(T))*T**2/MP*MeV_s
def ng(T): return 0.243587*T**3/hbc3
def ne(T, pairs):
    n = 0.88*eta*ng(T)
    if pairs:
        z = me/T
        s = sum((-1)**(k+1)/k*kn(2, k*z) for k in range(1, 30))
        n = n + 4*me**2*T*s/(2*np.pi**2)/hbc3
    return n
def KC(T, p): return 4*min(T/me, 1.)*ne(T, p)*sT*c
def KD(T, p): return ne(T, p)*sT*c*4*al/(3*np.pi)*min(T/me, 1.)**2*(4*np.pi**4/15)*(1-np.exp(-1.))
out = []
for T in (10, 3, 1, .3, .1, .05, .03, .01, 1e-3, 5e-4, 1e-4, 1e-5):
    out.append('T=%8.1e MeV  g=%.2e  KC/g: matter %.1e, +pairs %.1e   KD/g: matter %.1e, +pairs %.1e' % (
        T, g(T), KC(T,0)/g(T), KC(T,1)/g(T), KD(T,0)/g(T), KD(T,1)/g(T)))
for n, K in (('KD', KD), ('KC', KC)):
    f = lambda l: np.log(K(10**l, 1)/g(10**l))
    T = 10**brentq(f, -6, -2)
    out.append('%s/g = 1 at T = %.3g keV, 1+z = %.3g' % (n, T*1e3, T*1e6/2.3487e-4))
print('\n'.join(out)); open('thermal_output.txt', 'w', encoding='utf-8').write('\n'.join(out)+'\n')
