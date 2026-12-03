# bbn_w4_diag.py — разложение ветви Н2 из Р-169 (после счёта, в зачёт не идёт).
# η фиксировано (4,941e-10), состав x(T) — из прогона без движения; меняется только то, что включено.
# Запуск: python -P -E -X utf8 bbn_w4_diag.py all
import sys, os, json, time, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'bbn_w4_diag_output.txt')
CASES = [('none', 0.6), ('full', 0.6), ('weak', 0.6), ('photo', 0.6), ('clock', 0.6),
         ('weak_speed', 0.6), ('weak_eq', 0.6), ('full', 0.45), ('full', 0.9)]
if sys.argv[1] == 'all':
    open(OUT, 'w', encoding='utf-8').close()
    ps = []
    for part, cap in CASES:
        ps.append(subprocess.Popen([sys.executable, '-P', '-E', '-X', 'utf8', os.path.abspath(__file__), part, str(cap)]))
        while sum(p.poll() is None for p in ps) >= 4:
            time.sleep(2)
    for p in ps: p.wait()
    sys.exit(0)
part, cap = sys.argv[1], float(sys.argv[2])
src = open(os.path.join(HERE, 'bbn_w4.py'), encoding='utf-8').read()
head = src[:src.index('t0 = time.time()\n# итерация 0')]
def rep(a, b, k=1):
    global head
    assert head.count(a) == k, (a, head.count(a))
    head = head.replace(a, b)
rep('def gam2(TMeV):\n    s = s_of(TMeV)', 'def gam2(TMeV):\n    s = s_clk(TMeV)')
rep('            s = s_of(np.asarray(T, float) / MeV)\n            return 0.5 * (F(', '            s = s_weak(np.asarray(T, float) / MeV)\n            return 0.5 * (F(')
rep('        s = s_of(np.asarray(T, float) / MeV)\n        return 0.5 * (f0(', '        s = s_pho(np.asarray(T, float) / MeV)\n        return 0.5 * (f0(')
# превращения: только скорость (обе стороны ×f_W/f) или только сдвиг равновесия (f прежняя, b/f — новое)
rep("    wf, wb = two(Ff), two(Fb)\n", """    wf, wb = two(Ff), two(Fb)
    if PART == 'weak_speed':
        wf0 = wf; wb = (lambda T: Fb(T) * wf0(T) / Ff(T))
    if PART == 'weak_eq':
        wf0, wb0 = wf, wb; wb = (lambda T: wb0(T) * Ff(T) / wf0(T)); wf = (lambda T: Ff(T))
""")
PRE = f"PART = {part!r}\n"
sys.argv = ['x', json.dumps(dict(name='Н2', n=[4, 0], p=[1, 1], xcap=cap))]
G = {'__file__': os.path.join(HERE, 'bbn_w4.py'), '__name__': 'diag'}
exec(compile(PRE + head, 'bbn_w4_head', 'exec'), G)
import numpy as np
one = lambda T: np.ones_like(np.asarray(T, float))
s = G['s_of']
G['s_clk'] = s if part in ('full', 'clock') else one
G['s_weak'] = s if part in ('full', 'weak', 'weak_speed', 'weak_eq') else one
G['s_pho'] = s if part in ('full', 'photo') else one
ETA = 4.94120045142104e-10
G['run'](ETA)                                   # состав ещё не задан: s = 1
G['STATE']['lgT'], G['STATE']['x'] = G['x_from_rec']()
r = G['run'](ETA)
line = json.dumps(dict(part=part, xcap=cap, eta=ETA, x_max=float(G['STATE']['x'].max()), x_3=float(G['x_of'](3.)), **r), ensure_ascii=False)
print(line, flush=True)
open(OUT, 'a', encoding='utf-8').write(line + '\n')
