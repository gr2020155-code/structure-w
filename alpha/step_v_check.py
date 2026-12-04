"""Step of branch (c) on the alpha chain - rules: step_v_check_rules_2026-12-04.md (R-175).
Run: python -P -E -X utf8 step_v_check.py     (needs numpy, scipy)"""
import os, io, contextlib
from math import pi, sqrt, log
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'alpha_data_test.py'), encoding='utf-8').read()
old = 'a = 2 * pi * sqrt(hbar * G / c**3)\n'
assert src.count(old) == 1
res = {}
for name, s in (('2pi', old), ('sqrt(4pi)', 'a = sqrt(4 * pi) * sqrt(hbar * G / c**3)\n')):
    g = {'__name__': name}
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(src.replace(old, s), name, 'exec'), g)
    res[name] = (g['inv_far']('S3')[0], g['a'])
    print(f'step {name:9s}: a = {g["a"]:.4e} m; base chain (S3, parts) 1/alpha = {res[name][0]:.3f}')
d = res['sqrt(4pi)'][0] - res['2pi'][0]
kappa = 2 / (3 * pi)
# excess tail: the upper end moves with the step (quarks u,d,s,c,b,t: sum Nc*Q^2 = 5, c = pi/12, E0 = 0.3128 GeV)
E1 = 197.3269804 / res['2pi'][1] * 1e-18; E2 = 197.3269804 / res['sqrt(4pi)'][1] * 1e-18      # GeV
dt = kappa * (pi / 12) * 5 * log(log(E2 / 0.3128) / log(E1 / 0.3128))
tot = 137.280 + d + dt
print(f'shift of base chain {d:+.3f} (kappa*8*ln(sqrt(pi)) = {kappa*8*log(sqrt(pi)):+.3f}); tail change {dt:+.4f}')
for label, v in (('full chain (V-360)', tot), ('full chain, no excess above 58 GeV', 136.715 + d), ('full chain, no excess above 40 GeV', 136.700 + d)):
    print(f'{label}: 1/alpha = {v:.3f}  vs 137.036: {v-137.036:+.3f} ({(v-137.036)/0.130:+.1f} sigma) -> {"PASS" if abs(v-137.036) <= 0.26 else "FAIL"}')
