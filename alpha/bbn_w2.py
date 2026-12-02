# bbn_w2.py — лёгкие элементы в W с мерностью частиц (правила: bbn_w2_rules_2026-12-02.md, запись Р-167).
# Запускает PRyMordial (github.com/vallima/PRyMordial, коммит 725d8a8), скачанный в ../ext/PRyMordial.
# Скачанные файлы не меняются: копия PRyM_main.py с двумя переключателями пишется во временную папку,
# множители по мерности ставятся обёртками вокруг функций скоростей.
# Все ветви: python -P -E -X utf8 bbn_w2.py all
# Одна ветвь: python -P -E -X utf8 bbn_w2.py '<json config>'
import sys, os, json, time, importlib.util, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EXT = os.path.normpath(os.path.join(HERE, '..', 'ext', 'PRyMordial'))
DH = 2.527e-5                                   # Д-82
# Ветви: H — что входит в долю (e: фотоны + пары e±; g: только фотоны);
# k3 — множитель распада фотонами для 3D (2: 4 удара за такт; 3: 6 ударов); t3 — тритий 3D (иначе 2D);
# photo=False — распад фотонами без множителей (лабораторные данные).
BR = [dict(name=f'{h}-{p}', H=h, photo=ph, k3=k3, t3=t3)
      for h in ('e', 'g')
      for p, ph, k3, t3 in (('Ф0', False, None, False), ('Ф1а', True, 2, False),
                            ('Ф1б', True, 3, False), ('Ф1в', True, 3, True))]

if sys.argv[1] == 'all':
    import subprocess
    OUT = os.path.join(HERE, 'bbn_w2_output.txt')
    open(OUT, 'w', encoding='utf-8').close()
    for c in BR:
        c = dict(c, out=OUT)
        subprocess.run([sys.executable, '-P', '-E', '-X', 'utf8', os.path.abspath(__file__),
                        json.dumps(c, ensure_ascii=False)], check=True)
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
import PRyM.PRyM_nuclear_net63 as net

# копия PRyM_main с переключателем «только фотоны в доле»
src = open(os.path.join(EXT, 'PRyM', 'PRyM_main.py'), encoding='utf-8').read()
a = '            rho_tot = rho_pl+rho_3nu\n'
b = '            rho_tot = (rho_pl+rho_3nu) if not getattr(PRyMini,"W_H_photons_only",False) else PRyMthermo.rho_g(Tg)\n'
assert src.count(a) == 1
src = src.replace(a, b)
WD = os.path.join(tempfile.gettempdir(), 'bbn_w2_mod'); os.makedirs(WD, exist_ok=True)
mp = os.path.join(WD, 'PRyM_main_w.py'); open(mp, 'w', encoding='utf-8').write(src)
spec = importlib.util.spec_from_file_location('PRyM_main_w', mp)
pm = importlib.util.module_from_spec(spec); spec.loader.exec_module(pm)

# 1) нейтрино фона нет (А-137, предел): ни в доле, ни в реакциях
ini.W_H_photons_only = (cfg['H'] == 'g')
ini.DeltaNeff = -3. + 1e-6
th.delta_rho_nue = lambda *x: 0.
th.delta_rho_numu = lambda *x: 0.
ini.aTid_flag = False

# 2) столкновительные превращения n -> p вдвое чаще (нейтрон 2D — 4 удара, протон 1D — 2);
#    распад нейтрона без изменений: f_W = Fn + 2*(f - Fn), Fn — значение при T -> 0
Fn = ev.ComputeFn()
orig = nt.RecomputeWeakRates
diag = {}
def patched(Tvec):
    Tg, Tnu = Tvec
    r = orig([Tg, Tg * 1e-6])                   # числа заполнения нейтрино -> 0
    fH, bH, fM, bM, fL, bL = r
    w = lambda f: (lambda T: Fn + 2. * (f(T) - Fn))
    TK = np.array([10., 3., 1., 0.3]) * ini.MeV_to_Kelvin
    diag['f_over_Fn_HT'] = [float(fH(T) / Fn) for T in TK[:3]]
    diag['f_over_Fn_LT_end'] = float(fL(ini.T_end) / Fn)
    return [w(fH), bH, w(fM), bM, w(fL), bL]
nt.RecomputeWeakRates = patched

# 3) распад ядер фотонами — множитель по мерности ядра-мишени (1D = 1, 2D = 2, 3D = k3)
if cfg['photo']:
    k3 = float(cfg['k3']); kt = k3 if cfg['t3'] else 2.
    target = dict(npdg=2., dpHe3g=2., dntg=kt, tpag=k3, ddag=k3, He3nag=k3, taLi7g=k3, Li6nLi7g=k3,
                  He3aBe7g=k3, Li6pBe7g=k3, daLi6g=k3, He3tLi6g=k3, anpLi6g=k3, Be7pB8g=k3,
                  Li7nLi8g=k3, annHe6g=k3, Li7paag=k3)
    C = net.UpdateNuclearRates
    for r, k in target.items():
        f0 = getattr(C, r + '_bkwrd')
        setattr(C, r + '_bkwrd', (lambda f0, k: (lambda self, T: k * f0(self, T)))(f0, k))

def run(eta):
    ini.eta0b = eta
    r = pm.PRyMclass().PRyMresults()
    return dict(YPBBN=r[4], DoH=r[5]*1e-5, He3oH=r[6]*1e-5, Li7oH=r[7]*1e-10)

t0 = time.time()
from scipy.optimize import brentq
le = brentq(lambda le: np.log(run(np.exp(le))['DoH'] / DH), np.log(1e-10), np.log(3e-9), xtol=1e-5)
out = dict(cfg, eta=float(np.exp(le)))
out.update(run(out['eta'])); out.update(diag)
out['sec'] = round(time.time() - t0, 1)
line = json.dumps(out, ensure_ascii=False); print(line)
if cfg.get('out'):
    open(cfg['out'], 'a', encoding='utf-8').write(line + '\n')
