# bbn_w5.py — лёгкие элементы в W: скан закона часов нуклона H_W = A·(T/1 МэВ)^(n−2)·H_W0
# (правила: bbn_w5_rules_2026-12-03.md, запись Р-170).
# Запускает PRyMordial (github.com/vallima/PRyMordial, коммит 725d8a8), скачанный в ../ext/PRyMordial.
# Скачанные файлы не меняются: копия PRyM_main.py (начальный состав, темп ×clock²) пишется во временную папку.
# Все точки: python -P -E -X utf8 bbn_w5.py all
# Одна точка: python -P -E -X utf8 bbn_w5.py '<json config>'
import sys, os, json, time, importlib.util, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EXT = os.path.normpath(os.path.join(HERE, '..', 'ext', 'PRyMordial'))
DH = 2.527e-5                                   # Д-82
NS = (1., 1.5, 2., 2.5)
AS = (0.25, 0.35, 0.5, 0.7, 1., 1.4, 2., 2.8, 4.)

if sys.argv[1] == 'all':
    import subprocess
    OUT = os.path.join(HERE, 'bbn_w5_output.txt')
    open(OUT, 'w', encoding='utf-8').close()
    pts = [dict(n=n, A=A, out=OUT) for n in NS for A in AS]
    pts.sort(key=lambda c: (c['n'] != 2. or c['A'] != 1.))   # контроль первым
    procs = []
    for c in pts:                                # по 4 процесса одновременно
        procs.append(subprocess.Popen([sys.executable, '-P', '-E', '-X', 'utf8', os.path.abspath(__file__),
                                       json.dumps(c, ensure_ascii=False)]))
        while sum(p.poll() is None for p in procs) >= 4:
            time.sleep(5)
    for p in procs:
        p.wait()
    sys.exit(0)
cfg = json.loads(sys.argv[1])
n, A = float(cfg['n']), float(cfg['A'])

os.chdir(EXT)                                   # PRyM_init читает таблицы из os.getcwd()
sys.path.insert(0, EXT)
import PRyM.PRyM_init as ini
ini.numba_flag = False
ini.verbose_flag = False
ini.tau_n = 878.4                               # Д-111, ловушка
import PRyM.PRyM_thermo as th
import PRyM.PRyM_nTOp as nt
import PRyM.PRyM_eval_nTOp as ev

src = open(os.path.join(EXT, 'PRyM', 'PRyM_main.py'), encoding='utf-8').read()
reps = [('        Yn_i = Yni(PRyMini.T_start)\n        Yp_i = Ypi(PRyMini.T_start)\n',
         '        Yn_i = PRyMini.W_Yn_start\n        Yp_i = 1.-Yn_i\n'),
        ('            rho_tot = rho_pl+rho_3nu\n',
         '            rho_tot = (rho_pl+rho_3nu)*PRyMini.W_clock2(Tg)\n')]
for a, b in reps:
    assert src.count(a) == 1, a
    src = src.replace(a, b)
WD = os.path.join(tempfile.gettempdir(), 'bbn_w5_mod_%d' % os.getpid()); os.makedirs(WD, exist_ok=True)
mp = os.path.join(WD, 'PRyM_main_w.py'); open(mp, 'w', encoding='utf-8').write(src)
spec = importlib.util.spec_from_file_location('PRyM_main_w', mp)
pm = importlib.util.module_from_spec(spec); spec.loader.exec_module(pm)

# как в Р-168 при ε = 1
ini.W_Yn_start = 1.0                            # вначале все барионы — нейтроны (А-134)
ini.DeltaNeff = -3. + 1e-6                      # нейтрино фона нет (А-137, предел)
th.delta_rho_nue = lambda *x: 0.
th.delta_rho_numu = lambda *x: 0.
ini.aTid_flag = False
# часы нуклона: H -> A·(T/1 МэВ)^(n−2)·H  (Tg в МэВ)
ini.W_clock2 = lambda Tg: (A * (np.asarray(Tg, float) / 1.0) ** (n - 2.)) ** 2
# время счёта до T_end: при медленных поздних часах дольше
ini.t_end = 1e7 * max(1., 3. * 10 ** (3 * (n - 2.)) / A)

Fn = ev.ComputeFn()
orig = nt.RecomputeWeakRates
diag = {}
def patched(Tvec):
    Tg, Tnu = Tvec
    r = orig([Tg, Tg * 1e-6])                   # числа заполнения нейтрино -> 0
    diag['f_over_Fn_LT_end'] = float(r[4](ini.T_end) / Fn)
    return r
nt.RecomputeWeakRates = patched

def run(eta):
    ini.eta0b = eta
    r = pm.PRyMclass().PRyMresults()
    return dict(YPBBN=float(r[4]), DoH=float(r[5]*1e-5), He3oH=float(r[6]*1e-5), Li7oH=float(r[7]*1e-10))

t0 = time.time()
out = dict(n=n, A=A)
try:
    pts = {}
    for e in (3e-10, 4.5e-10, 6.5e-10):
        pts[e] = run(e)
    for k in range(6):                           # интерполяция lg D по lg η, затем уточнение
        es = np.array(sorted(pts)); ds = np.array([pts[e]['DoH'] for e in es])
        ok = np.isfinite(ds) & (ds > 0)
        x, y = np.log(es[ok]), np.log(ds[ok])
        i = np.argsort(np.abs(y - np.log(DH)))[:2]
        sl = (y[i[0]] - y[i[1]]) / (x[i[0]] - x[i[1]])
        e_new = float(np.exp(x[i[0]] + (np.log(DH) - y[i[0]]) / sl))
        e_new = min(max(e_new, 1e-11), 1e-8)
        pts[e_new] = run(e_new)
        if abs(pts[e_new]['DoH'] / DH - 1) < 0.003:
            break
    out['eta'] = e_new
    out.update(pts[e_new])
    out['DoH_err'] = pts[e_new]['DoH'] / DH - 1
except Exception as ex:
    out['error'] = repr(ex)[:300]
out.update(diag)
out['t_end'] = ini.t_end
out['sec'] = round(time.time() - t0, 1)
line = json.dumps(out, ensure_ascii=False); print(line, flush=True)
if cfg.get('out'):
    open(cfg['out'], 'a', encoding='utf-8').write(line + '\n')
