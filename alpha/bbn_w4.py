# bbn_w4.py — лёгкие элементы в W: часы нуклона и доли толкающих/тормозящих ударов
# (правила: bbn_w4_rules_2026-12-03.md, запись Р-169).
# Запускает PRyMordial (github.com/vallima/PRyMordial, коммит 725d8a8), скачанный в ../ext/PRyMordial.
# Скачанные файлы не меняются: копия PRyM_main.py (начальный состав, темп ×γ², запись состава)
# пишется во временную папку, остальное — обёртки вокруг функций.
# Все ветви: python -P -E -X utf8 bbn_w4.py all
# Одна ветвь: python -P -E -X utf8 bbn_w4.py '<json config>'
import sys, os, json, time, importlib.util, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EXT = os.path.normpath(os.path.join(HERE, '..', 'ext', 'PRyMordial'))
DH = 2.527e-5                                   # Д-82
XCAP = 0.6       # техническое: доля нейтронов для r не выше 0,6 (только первые мс, пока начальное «все нейтроны» не забыто)
# Ветви: удары за такт (сзади, навстречу): нейтрон 4, протон 2 (А-139)
BR = [dict(name='Н0', n=[2, 2], p=[1, 1]),
      dict(name='Н1', n=[3, 1], p=[1, 1]),
      dict(name='Н2', n=[4, 0], p=[1, 1])]

if sys.argv[1] == 'all':
    import subprocess
    OUT = os.path.join(HERE, 'bbn_w4_output.txt')
    open(OUT, 'w', encoding='utf-8').close()
    procs = [subprocess.Popen([sys.executable, '-P', '-E', '-X', 'utf8', os.path.abspath(__file__),
                               json.dumps(dict(c, out=OUT), ensure_ascii=False)]) for c in BR]
    for p in procs:
        p.wait()
    sys.exit(0)
cfg = json.loads(sys.argv[1])
if 'xcap' in cfg:
    XCAP = float(cfg['xcap'])

os.chdir(EXT)                                   # PRyM_init читает таблицы из os.getcwd()
sys.path.insert(0, EXT)
import PRyM.PRyM_init as ini
ini.numba_flag = False
ini.verbose_flag = False
ini.tau_n = 878.4                               # Д-111, ловушка
import PRyM.PRyM_thermo as th
import PRyM.PRyM_nTOp as nt
import PRyM.PRyM_eval_nTOp as ev
import PRyM.PRyM_nuclear_net63 as net
MeV = ini.MeV_to_Kelvin

# --- копия PRyM_main: начальный состав, темп ×γ², запись состава свободных нуклонов ---
src = open(os.path.join(EXT, 'PRyM', 'PRyM_main.py'), encoding='utf-8').read()
reps = [
 ('        Yn_i = Yni(PRyMini.T_start)\n        Yp_i = Ypi(PRyMini.T_start)\n',
  '        Yn_i = PRyMini.W_Yn_start\n        Yp_i = 1.-Yn_i\n'),
 ('            rho_tot = rho_pl+rho_3nu\n',
  '            rho_tot = (rho_pl+rho_3nu)*PRyMini.W_gam2(Tg)\n'),
 ('        def Y_prime_HT(t,Y):\n',
  '        def Y_prime_HT(t,Y):\n            PRyMini.W_rec.append((T_of_t(t),Y[0],Y[1]))\n'),
 ('            def Y_prime_MT(t,Y):\n',
  '            def Y_prime_MT(t,Y):\n                PRyMini.W_rec.append((T_of_t(t),Y[0],Y[1]))\n'),
 ('            def Y_prime_LT(t,Y):\n',
  '            def Y_prime_LT(t,Y):\n                PRyMini.W_rec.append((T_of_t(t),Y[0],Y[1]))\n'),
]
for a, b in reps:
    assert src.count(a) == 1, a
    src = src.replace(a, b)
WD = os.path.join(tempfile.gettempdir(), 'bbn_w4_mod_%d' % os.getpid()); os.makedirs(WD, exist_ok=True)
mp = os.path.join(WD, 'PRyM_main_w.py'); open(mp, 'w', encoding='utf-8').write(src)
spec = importlib.util.spec_from_file_location('PRyM_main_w', mp)
pm = importlib.util.module_from_spec(spec); spec.loader.exec_module(pm)

# --- как в Р-168 при ε = 1 ---
ini.W_Yn_start = 1.0                            # вначале все барионы — нейтроны (А-134)
ini.DeltaNeff = -3. + 1e-6                      # нейтрино фона нет (А-137, предел)
th.delta_rho_nue = lambda *x: 0.
th.delta_rho_numu = lambda *x: 0.
ini.aTid_flag = False
ini.W_rec = []

# --- доля нейтронов x(T) и скорость нуклона s(T) ---
kn_b, kn_f = cfg['n']; kp_b, kp_f = cfg['p']
STATE = dict(lgT=None, x=None)                  # x по lg T [МэВ] из прошлого прогона
def x_of(TMeV):
    if STATE['x'] is None:
        return np.zeros_like(np.asarray(TMeV, float))
    v = np.interp(np.log10(TMeV), STATE['lgT'], STATE['x'])
    return np.clip(v, 0., XCAP)
def s_of(TMeV):
    x = x_of(TMeV)
    r = (x * kn_b + (1 - x) * kp_b) / (x * kn_f + (1 - x) * kp_f)
    return r ** 0.25                             # s⁴ = r (правила, п. 1)
def gam2(TMeV):
    s = s_of(TMeV)
    return (0.5 * (s + 1. / s)) ** 2             # часы нуклона: темп ×γ
ini.W_gam2 = gam2

def x_from_rec():
    a = np.array(ini.W_rec)
    a = a[np.isfinite(a).all(1) & (a[:, 0] > 0)]
    lg = np.log10(a[:, 0]); xs = a[:, 1] / np.maximum(a[:, 1] + a[:, 2], 1e-300)
    edges = np.linspace(np.log10(ini.T_end / MeV) - 0.01, np.log10(ini.T_start / MeV) + 0.01, 241)
    idx = np.digitize(lg, edges)
    L, X = [], []
    for i in range(1, len(edges)):
        m = idx == i
        if m.sum() >= 3:
            L.append(0.5 * (edges[i - 1] + edges[i])); X.append(float(np.median(xs[m])))
    return np.array(L), np.array(X)

# --- превращения n <-> p: среднее двух потоков, R(sT) и R(T/s) ---
Fn = ev.ComputeFn()
orig = nt.RecomputeWeakRates
diag = dict(weak_above_table=0)
def combo(fs):
    rng = sorted([(float(f.x.min()), float(f.x.max()), f) for f in fs], key=lambda z: z[0])
    Tmin, Tmax = rng[0][0], max(z[1] for z in rng)
    ftop = [z[2] for z in rng if z[1] == Tmax][0]
    pw = np.log(ftop(Tmax) / ftop(0.9 * Tmax)) / np.log(1 / 0.9)   # степенное продолжение вверх
    def F(T):
        T = np.atleast_1d(np.asarray(T, float)); out = np.empty_like(T)
        for i, t in enumerate(T):
            if t >= Tmax:
                out[i] = ftop(Tmax) * (t / Tmax) ** pw
                if t > Tmax * 1.0001: diag['weak_above_table'] += 1
            elif t <= Tmin:
                out[i] = rng[0][2](Tmin)
            else:
                for a, b, f in rng:
                    if a <= t <= b:
                        out[i] = f(t); break
        return out if out.size > 1 else out[0]
    return F, Tmax
def patched(Tvec):
    Tg, Tnu = Tvec
    fH, bH, fM, bM, fL, bL = orig([Tg, Tg * 1e-6])   # числа заполнения нейтрино -> 0
    Ff, Tmax = combo([fH, fM, fL]); Fb, _ = combo([bH, bM, bL])
    diag['weak_table_Tmax_MeV'] = Tmax / MeV
    def two(F):
        def W(T):
            s = s_of(np.asarray(T, float) / MeV)
            return 0.5 * (F(np.asarray(T) * s) + F(np.asarray(T) / s))
        return W
    wf, wb = two(Ff), two(Fb)
    diag['f_over_Fn_T_end'] = float(wf(ini.T_end) / Fn)
    return [wf, wb, wf, wb, wf, wb]
nt.RecomputeWeakRates = patched

# --- распад ядер фотонами: среднее двух потоков ---
C = net.UpdateNuclearRates
PHOTO = [n[:-6] for n in dir(C) if n.endswith('g_bkwrd')]
for r in PHOTO:
    f0 = getattr(C, r + '_bkwrd')
    def w(self, T, f0=f0):
        s = s_of(np.asarray(T, float) / MeV)
        return 0.5 * (f0(self, T * s) + f0(self, T / s))
    setattr(C, r + '_bkwrd', w)

def run(eta):
    ini.eta0b = eta
    ini.W_rec = []
    r = pm.PRyMclass().PRyMresults()
    return dict(YPBBN=r[4], DoH=r[5]*1e-5, He3oH=r[6]*1e-5, Li7oH=r[7]*1e-10)

from scipy.optimize import brentq
def fit():
    g = lambda le: np.log(run(np.exp(le))['DoH'] / DH)
    try:
        le = brentq(g, np.log(2e-10), np.log(1.2e-9), xtol=1e-5)
    except ValueError:
        le = brentq(g, np.log(1e-10), np.log(3e-9), xtol=1e-5)
    eta = float(np.exp(le))
    res = run(eta)                               # последний прогон — с записью состава
    return eta, res

def emit(d):
    line = json.dumps(d, ensure_ascii=False); print(line, flush=True)
    if cfg.get('out'):
        open(cfg['out'], 'a', encoding='utf-8').write(line + '\n')

def probe(it, eta, res, t0):
    d = dict(name=cfg['name'], n=cfg['n'], p=cfg['p'], xcap=XCAP, iter=it, eta=eta, **res)
    for T in (3., 1., 0.8, 0.5, 0.2, 0.07, 0.03):
        s = float(s_of(T)); d[f'T{T}'] = dict(x=round(float(x_of(T)), 4), s=round(s, 4), gam=round(0.5*(s+1/s), 4))
    d['photo_reactions'] = len(PHOTO)
    d.update(diag); d['sec'] = round(time.time() - t0, 1)
    emit(d)

t0 = time.time()
# итерация 0: состав без движения (s = 1) при η Р-168 (ε = 1)
run(4.94120045142104e-10)
STATE['lgT'], STATE['x'] = x_from_rec()
if cfg.get('test'):                                # техническая проверка: один прогон при том же η
    res = run(4.94120045142104e-10)
    probe(0, 4.94120045142104e-10, res, t0)
    sys.exit(0)
prevY = None
for it in range(1, 5):
    eta, res = fit()
    probe(it, eta, res, t0)
    STATE['lgT'], STATE['x'] = x_from_rec()        # состав этой итерации — для следующей
    if cfg['n'] == [2, 2] and cfg['p'] == [1, 1]:
        break                                      # Н0: s = 1 при любом составе
    if prevY is not None and abs(res['YPBBN'] - prevY) < 5e-4:
        break
    prevY = res['YPBBN']
