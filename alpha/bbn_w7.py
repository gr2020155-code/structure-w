# bbn_w7.py — нейтрино рождают сами пары e± (правила: bbn_w7_rules_2026-12-03.md, запись Р-172).
# PRyMordial (коммит 725d8a8) в ../ext/PRyMordial, скачанные файлы не меняются.
# Все ветви: python -P -E -X utf8 bbn_w7.py run_all ; одна: '<json>'
import sys, os, json, time, importlib.util, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
EXT = os.path.normpath(os.path.join(HERE, '..', 'ext', 'PRyMordial'))
DH = 2.527e-5                                   # Д-82
OUT = os.path.join(HERE, 'bbn_w7_output.txt')
BR = [('К', 10., 1.), ('Н', 10., .1), ('Н-а', 10., .3), ('Н-б', 10., .03),
      ('Н5', 5., .1), ('Н3', 3., .1), ('Н2', 2., .1)]
if sys.argv[1] == 'run_all':
    import subprocess
    open(OUT, 'w', encoding='utf-8').close(); ps = []
    for nm, T0, x in BR:
        ps.append(subprocess.Popen([sys.executable, '-P', '-E', '-X', 'utf8', os.path.abspath(__file__), json.dumps(dict(name=nm, T0=T0, x=x))]))
        while sum(p.poll() is None for p in ps) >= 4: time.sleep(3)
    for p in ps: p.wait()
    sys.exit(0)
cfg = json.loads(sys.argv[1])
os.chdir(EXT); sys.path.insert(0, EXT)
import PRyM.PRyM_init as ini
ini.numba_flag = False; ini.verbose_flag = False; ini.tau_n = 878.4
ini.T_start = cfg['T0'] * ini.MeV_to_Kelvin
import PRyM.PRyM_thermo as th
src = open(os.path.join(EXT, 'PRyM', 'PRyM_main.py'), encoding='utf-8').read()
reps = [('        Yn_i = Yni(PRyMini.T_start)\n        Yp_i = Ypi(PRyMini.T_start)\n', '        Yn_i = 1.0\n        Yp_i = 0.0\n'),
        ('                Tini_vec = [Tstart_MeV,Tstart_MeV]\n', '                Tini_vec = [Tstart_MeV,PRyMini.W_x*Tstart_MeV]\n'),
        ('t_eval=np.log(T_sol_vec)', 't_eval=np.clip(np.log(T_sol_vec),Tini_vec[0],Tini_vec[1])'),
        ('        t_of_T = interp1d(Tg_vec[:],t_vec[:]', '        PRyMini.W_bg = (t_vec,Tg_vec,Tnu_vec)\n        t_of_T = interp1d(Tg_vec[:],t_vec[:]')]
for a, b in reps:
    assert src.count(a) == 1, (a, src.count(a))
    src = src.replace(a, b)
WD = os.path.join(tempfile.gettempdir(), 'bbn_w7_mod_%d' % os.getpid()); os.makedirs(WD, exist_ok=True)
mp = os.path.join(WD, 'PRyM_main_w.py'); open(mp, 'w', encoding='utf-8').write(src)
spec = importlib.util.spec_from_file_location('PRyM_main_w', mp)
pm = importlib.util.module_from_spec(spec); spec.loader.exec_module(pm)
ini.W_x = cfg['x']
def run(eta):
    ini.eta0b = eta
    r = pm.PRyMclass().PRyMresults()
    return dict(Neff=float(r[0]), YPBBN=float(r[4]), DoH=float(r[5]*1e-5), He3oH=float(r[6]*1e-5), Li7oH=float(r[7]*1e-10))
from scipy.optimize import brentq
t0 = time.time(); out = dict(cfg)
try:
    le = brentq(lambda le: np.log(run(np.exp(le))['DoH'] / DH), np.log(3e-10), np.log(1e-9), xtol=1e-5)
    out['eta'] = float(np.exp(le)); out.update(run(out['eta']))
    t, Tg, Tn = ini.W_bg
    out['Tnu_over_T'] = {str(T): round(float(np.interp(-T, -Tg, Tn / Tg)), 4) for T in (8., 4., 2., 1., .5, .1, .01) if T < Tg[0]}
    out['rho_nu_over_gamma'] = float(3 * th.rho_nu(Tn[-1]) / th.rho_g(Tg[-1]))
except Exception as e:
    out['error'] = repr(e)[:300]
out['sec'] = round(time.time() - t0, 1)
line = json.dumps(out, ensure_ascii=False); print(line, flush=True)
open(OUT, 'a', encoding='utf-8').write(line + '\n')
