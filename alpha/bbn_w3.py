# bbn_w3.py — лёгкие элементы в W: доля пар e± ε от тепловой (правила: bbn_w3_rules_2026-12-02.md, запись Р-168).
# Запускает PRyMordial (github.com/vallima/PRyMordial, коммит 725d8a8), скачанный в ../ext/PRyMordial.
# Скачанные файлы не меняются: копия PRyM_main.py (начальный состав) пишется во временную папку,
# множители ставятся обёртками вокруг функций.
# Все ветви: python -P -E -X utf8 bbn_w3.py all
# Одна ветвь: python -P -E -X utf8 bbn_w3.py '<json config>'
import sys, os, json, time, importlib.util, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EXT = os.path.normpath(os.path.join(HERE, '..', 'ext', 'PRyMordial'))
DH = 2.527e-5                                   # Д-82
# Ветви: ε — доля пар e± от тепловой (в доле закона А-105 и в превращениях n <-> p)
BR = [dict(name=f'eps={e}', eps=e) for e in (0., 0.1, 0.25, 0.5, 0.75, 1., 1.5, 2., 3., 4.)]

if sys.argv[1] == 'all':
    import subprocess
    OUT = os.path.join(HERE, 'bbn_w3_output.txt')
    open(OUT, 'w', encoding='utf-8').close()
    procs = []
    for c in BR:                                 # по 4 процесса одновременно
        c = dict(c, out=OUT)
        procs.append(subprocess.Popen([sys.executable, '-P', '-E', '-X', 'utf8', os.path.abspath(__file__),
                                       json.dumps(c, ensure_ascii=False)]))
        while sum(p.poll() is None for p in procs) >= 4:
            time.sleep(5)
    for p in procs:
        p.wait()
    sys.exit(0)
cfg = json.loads(sys.argv[1])

os.chdir(EXT)                                   # PRyM_init читает таблицы из os.getcwd()
sys.path.insert(0, EXT)
import PRyM.PRyM_init as ini
ini.numba_flag = False
ini.verbose_flag = False
ini.tau_n = 878.4                               # Д-111, ловушка
import PRyM.PRyM_thermo as th
import PRyM.PRyM_nTOp as nt
import PRyM.PRyM_eval_nTOp as ev

# копия PRyM_main с заданным начальным составом
src = open(os.path.join(EXT, 'PRyM', 'PRyM_main.py'), encoding='utf-8').read()
a2 = '        Yn_i = Yni(PRyMini.T_start)\n        Yp_i = Ypi(PRyMini.T_start)\n'
b2 = '        Yn_i = PRyMini.W_Yn_start\n        Yp_i = 1.-Yn_i\n'
assert src.count(a2) == 1
src = src.replace(a2, b2)
WD = os.path.join(tempfile.gettempdir(), 'bbn_w3_mod_%d' % os.getpid()); os.makedirs(WD, exist_ok=True)
mp = os.path.join(WD, 'PRyM_main_w.py'); open(mp, 'w', encoding='utf-8').write(src)
spec = importlib.util.spec_from_file_location('PRyM_main_w', mp)
pm = importlib.util.module_from_spec(spec); spec.loader.exec_module(pm)

# 0) вначале все барионы — нейтроны из «ноля» (А-134, В-452)
ini.W_Yn_start = 1.0
# 1) нейтрино фона нет (А-137, предел): ни в доле, ни в реакциях
ini.DeltaNeff = -3. + 1e-6
th.delta_rho_nue = lambda *x: 0.
th.delta_rho_numu = lambda *x: 0.
ini.aTid_flag = False
# 2) пары e±: доля ε от тепловой — в плотности, давлении, энтропии плазмы (и поправках КЭД)
eps = float(cfg['eps'])
for nm in ('rho_e', 'p_e', 'drho_e_dT', 'PofT', 'dPdT', 'd2PdT2'):
    f0 = getattr(th, nm)
    setattr(th, nm, (lambda f0: (lambda *x: eps * f0(*x)))(f0))
# 3) превращения n <-> p идут через пары e± -> столкновительная часть ×ε в обе стороны
#    (А-140: отношение превращающих ударов 1); распад нейтрона без изменений:
#    f_W = F0 + ε·(f − F0), b_W = ε·b, F0 — значение при T -> 0
Fn = ev.ComputeFn()
orig = nt.RecomputeWeakRates
diag = {}
def patched(Tvec):
    Tg, Tnu = Tvec
    fH, bH, fM, bM, fL, bL = orig([Tg, Tg * 1e-6])   # числа заполнения нейтрино -> 0
    wf = lambda f: (lambda T: Fn + eps * (f(T) - Fn))
    wb = lambda b: (lambda T: eps * b(T))
    diag['f_over_Fn_LT_end'] = float(fL(ini.T_end) / Fn)
    return [wf(fH), wb(bH), wf(fM), wb(bM), wf(fL), wb(bL)]
nt.RecomputeWeakRates = patched

def run(eta):
    ini.eta0b = eta
    r = pm.PRyMclass().PRyMresults()
    return dict(YPBBN=r[4], DoH=r[5]*1e-5, He3oH=r[6]*1e-5, Li7oH=r[7]*1e-10)

t0 = time.time()
from scipy.optimize import brentq
out = dict(cfg)
try:
    le = brentq(lambda le: np.log(run(np.exp(le))['DoH'] / DH), np.log(1e-10), np.log(3e-9), xtol=1e-5)
    out['eta'] = float(np.exp(le))
    out.update(run(out['eta']))
except ValueError:                               # D/H не пересекает данные на [1e-10, 3e-9]
    out['eta'] = None
    out['edges'] = {str(e): run(e) for e in (1e-10, 3e-9)}
out.update(diag)
out['sec'] = round(time.time() - t0, 1)
line = json.dumps(out, ensure_ascii=False)
print(line)
if cfg.get('out'):
    open(cfg['out'], 'a', encoding='utf-8').write(line + '\n')
