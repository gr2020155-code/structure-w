# bbn_w6.py — фотоны из «ноля» и ⁷Be (правила: bbn_w6_rules_2026-12-03.md, запись Р-171).
# PRyMordial (коммит 725d8a8) в ../ext/PRyMordial, скачанные файлы не меняются.
# Запуск: python -P -E -X utf8 bbn_w6.py <A> <eta>
import sys, os, json, importlib.util, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
EXT = os.path.normpath(os.path.join(HERE, '..', 'ext', 'PRyMordial'))
A, ETA = float(sys.argv[1]), float(sys.argv[2])
os.chdir(EXT); sys.path.insert(0, EXT)
import PRyM.PRyM_init as ini
ini.numba_flag = False; ini.verbose_flag = False; ini.tau_n = 878.4
import PRyM.PRyM_thermo as th
import PRyM.PRyM_nTOp as nt
src = open(os.path.join(EXT, 'PRyM', 'PRyM_main.py'), encoding='utf-8').read()
reps = [('        Yn_i = Yni(PRyMini.T_start)\n        Yp_i = Ypi(PRyMini.T_start)\n', '        Yn_i = 1.0\n        Yp_i = 0.0\n'),
        ('            rho_tot = rho_pl+rho_3nu\n', '            rho_tot = (rho_pl+rho_3nu)*PRyMini.W_A**2\n'),
        ('            def Y_prime_MT(t,Y):\n', '            def Y_prime_MT(t,Y):\n                PRyMini.W_rec.append((t,T_of_t(t),Hubble(T_of_t(t),1e-6,1e-6))+tuple(Y[:8]))\n'),
        ('            def Y_prime_LT(t,Y):\n', '            def Y_prime_LT(t,Y):\n                PRyMini.W_rec.append((t,T_of_t(t),Hubble(T_of_t(t),1e-6,1e-6))+tuple(Y[:8]))\n')]
for a, b in reps:
    assert src.count(a) == 1, a
    src = src.replace(a, b)
WD = os.path.join(tempfile.gettempdir(), 'bbn_w6_mod_%d' % os.getpid()); os.makedirs(WD, exist_ok=True)
mp = os.path.join(WD, 'PRyM_main_w.py'); open(mp, 'w', encoding='utf-8').write(src)
spec = importlib.util.spec_from_file_location('PRyM_main_w', mp)
pm = importlib.util.module_from_spec(spec); spec.loader.exec_module(pm)
ini.W_A = A; ini.W_rec = []
ini.DeltaNeff = -3. + 1e-6; th.delta_rho_nue = lambda *x: 0.; th.delta_rho_numu = lambda *x: 0.; ini.aTid_flag = False
orig = nt.RecomputeWeakRates
nt.RecomputeWeakRates = lambda Tv: orig([Tv[0], Tv[0] * 1e-6])
ini.eta0b = ETA; r = pm.PRyMclass().PRyMresults()
ex = {k: v / 1000. for k, v in ini.NuclExcessMass.items()}            # МэВ
thr_Be = ex['He3'] + ex['a'] - ex['Be7']; thr_d = ex['n'] + ex['p'] - ex['d']
R = np.array(ini.W_rec); R = R[np.argsort(R[:, 0])]
t, T, H = R[:, 0], R[:, 1], R[:, 2]
# сглаживание пробных шагов решателя: медиана по 400 ячейкам lg t
ed = np.linspace(np.log10(t[0]), np.log10(t[-1]), 401); ix = np.digitize(np.log10(t), ed)
G = np.array([np.median(R[ix == i], axis=0) for i in range(1, 402) if (ix == i).any()])
Tg, Hg, d, Be = G[:, 1], G[:, 2], G[:, 5], G[:, 10]
Bef = Be[-1] if Be[-1] > 0.5 * Be.max() else Be.max()
def T_at(fr): return float(Tg[np.argmax(Be >= fr * Bef)])
T10, T50, TD = T_at(.1), T_at(.5), float(Tg[np.argmax(d)])
me, hc, c = 0.510999, 1.973270e-11, 2.99792458e10                     # МэВ, МэВ·см, см/с
re2 = 7.940788e-26                                                    # r_e² см²
def KN(E):
    x = E / me; L = np.log(1 + 2 * x)
    return 2 * np.pi * re2 * ((1 + x) / x**2 * (2 * (1 + x) / (1 + 2 * x) - L / x) + L / (2 * x) - (1 + 3 * x) / (1 + 2 * x)**2)
p = np.linspace(0, 1, 20001)[1:]
def npair(T):                                                         # e⁺ + e⁻ тепловые, см⁻³
    q = p * 40 * max(T, np.sqrt(me * T)); E = np.sqrt(q * q + me * me)
    return 4 * np.trapezoid(q * q / (np.exp(E / T) + 1), q) / (2 * np.pi**2) / hc**3
out = dict(A=A, eta=ETA, Y=float(r[4]), D=float(r[5] * 1e-5), Li=float(r[7] * 1e-10), thr_Be=thr_Be, thr_d=thr_d,
           T10=T10, T50=T50, TD=TD, L1_E_T10=2.701 * T10, L1_E_T50=2.701 * T50,
           L2_r_min=thr_Be / T10, L2_r_max=thr_d / T50 * 2, L2_r_Dsafe=thr_d / TD, tau={})
Yp = float(r[4])
for nm, TT in (('T10', T10), ('T50', T50), ('T50/2', T50 / 2)):
    nb = ETA * 2 * 1.2020569 / np.pi**2 * TT**3 / hc**3
    ne = nb * (1 - Yp / 2); npm = npair(TT)
    h = float(np.interp(TT, Tg[::-1], Hg[::-1]))
    out['tau'][nm] = dict(T=TT, H=h, ne=ne, pairs=npm, tau_e=ne * KN(1.9) * c / h, tau_all=(ne + npm) * KN(1.9) * c / h)
line = json.dumps(out, ensure_ascii=False); print(line)
open(os.path.join(HERE, 'bbn_w6_output.txt'), 'a', encoding='utf-8').write(line + '\n')
