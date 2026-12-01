# bbn_w.py — лёгкие элементы в W (правила: bbn_w_rules_2026-12-01.md, запись Р-166).
# Запускает PRyMordial (github.com/vallima/PRyMordial, коммит 725d8a8), скачанный в ../ext/PRyMordial.
# Скачанные файлы не меняются: копия PRyM_main.py с двумя переключателями пишется во временную папку.
# Все ветви: python -P -E -X utf8 bbn_w.py all
# Одна ветвь: python -P -E -X utf8 bbn_w.py '<json config>'
# config: name, nu_exp (bool), nu_rates (bool), H_photons_only (bool), Yn_start (null|float),
#         tau_n (s), eta (float) or fit_DH (float target), out (path to json lines)
import sys, os, json, time, importlib.util
import numpy as np

EXT = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'ext', 'PRyMordial'))
HERE = os.path.dirname(os.path.abspath(__file__))
BR = [
 dict(name='О', fit_DH=2.527e-5),
 dict(name='О', fit_DH=2.527e-5, tau_n=887.7),
 dict(name='W0', nu_exp=False, nu_rates=False, fit_DH=2.527e-5),
 dict(name='W0', nu_exp=False, nu_rates=False, fit_DH=2.527e-5, tau_n=887.7),
 dict(name='Wn', nu_exp=False, nu_rates=False, Yn_start=1.0, fit_DH=2.527e-5),
 dict(name='Wγ', nu_exp=False, nu_rates=False, H_photons_only=True, fit_DH=2.527e-5),
 dict(name='Wр', nu_rates=False, fit_DH=2.527e-5),
 dict(name='Wт', nu_exp=False, fit_DH=2.527e-5),
]
if sys.argv[1] == 'all':
    import subprocess
    OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'bbn_w_output.txt')
    open(OUT, 'w', encoding='utf-8').close()
    for c in BR:
        c = dict(c, tau_n=c.get('tau_n', 878.4), out=OUT)
        subprocess.run([sys.executable, '-P', '-E', '-X', 'utf8', os.path.abspath(__file__), json.dumps(c, ensure_ascii=False)], check=True)
    sys.exit(0)
cfg = json.loads(sys.argv[1])

os.chdir(EXT)                 # PRyM_init reads rate tables from os.getcwd()
sys.path.insert(0, EXT)
import PRyM.PRyM_init as ini
ini.numba_flag = False        # numba not installed
ini.verbose_flag = False
ini.tau_n = cfg.get('tau_n', 878.4)
import PRyM.PRyM_thermo as th
import PRyM.PRyM_nTOp as nt

# private patched copy of PRyM_main (two switches; everything else unchanged)
src = open(os.path.join(EXT, 'PRyM', 'PRyM_main.py'), encoding='utf-8').read()
a = '            rho_tot = rho_pl+rho_3nu\n'
b = '            rho_tot = (rho_pl+rho_3nu) if not getattr(PRyMini,"W_H_photons_only",False) else PRyMthermo.rho_g(Tg)\n'
a2 = '        Yn_i = Yni(PRyMini.T_start)\n        Yp_i = Ypi(PRyMini.T_start)\n'
b2 = ('        Yn_i = Yni(PRyMini.T_start) if getattr(PRyMini,"W_Yn_start",None) is None else PRyMini.W_Yn_start\n'
      '        Yp_i = 1.-Yn_i\n')
assert src.count(a) == 1 and src.count(a2) == 1
src = src.replace(a, b).replace(a2, b2)
import tempfile
WD = os.path.join(tempfile.gettempdir(), 'bbn_w_mod'); os.makedirs(WD, exist_ok=True)
mp = os.path.join(WD, 'PRyM_main_w.py')
open(mp, 'w', encoding='utf-8').write(src)
spec = importlib.util.spec_from_file_location('PRyM_main_w', mp)
pm = importlib.util.module_from_spec(spec); spec.loader.exec_module(pm)

# switches
ini.W_H_photons_only = bool(cfg.get('H_photons_only', False))
ini.W_Yn_start = cfg.get('Yn_start')
if not cfg.get('nu_exp', True):
    ini.DeltaNeff = -3. + 1e-6                      # neutrino energy density ~ 0
    th.delta_rho_nue = lambda *x: 0.                # no nu <-> plasma energy exchange
    th.delta_rho_numu = lambda *x: 0.
    ini.aTid_flag = False                           # a(T) from plasma entropy only
orig = nt.RecomputeWeakRates
cache = {}
def patched(Tvec):
    if 'r' not in cache:
        Tg, Tnu = Tvec
        if not cfg.get('nu_rates', True):
            Tnu = Tg * 1e-6                         # neutrino occupation -> 0 (no incoming nu, no blocking)
        cache['r'] = orig([Tg, Tnu])
    return cache['r']
nt.RecomputeWeakRates = patched

def run(eta):
    ini.eta0b = eta
    r = pm.PRyMclass().PRyMresults()
    return dict(Neff=r[0], YPCMB=r[3], YPBBN=r[4], DoH=r[5]*1e-5, He3oH=r[6]*1e-5, Li7oH=r[7]*1e-10)

t0 = time.time()
out = dict(cfg)
if 'fit_DH' in cfg:
    from scipy.optimize import brentq
    tgt = cfg['fit_DH']
    f = lambda le: np.log(run(np.exp(le))['DoH'] / tgt)
    le = brentq(f, np.log(2e-10), np.log(2e-9), xtol=1e-5)
    out['eta'] = float(np.exp(le))
else:
    out['eta'] = cfg.get('eta') or ini.eta0b
out.update(run(out['eta']))
out['sec'] = round(time.time() - t0, 1)
line = json.dumps(out, ensure_ascii=False)
print(line)
if cfg.get('out'):
    open(cfg['out'], 'a', encoding='utf-8').write(line + '\n')
