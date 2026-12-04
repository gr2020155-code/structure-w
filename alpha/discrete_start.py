"""Sum over layers vs continuum logarithm at the step - rules: discrete_start_rules_2026-12-04.md.
Run: python -I -X utf8 discrete_start.py"""
from math import log
N = 10**6
slope, err, data = 1.6977, 0.130, 137.036
def d(f, start=1): return sum(f(n) for n in range(start, N + 1)) - log(N)
cases = {'A n>=1': d(lambda n: 1/n), 'B first half': d(lambda n: 1/n) - 0.5,
         'C n+1/2': d(lambda n: 1/(n+0.5)), 'D n>=2': d(lambda n: 1/n, 2), 'E n-1/2': d(lambda n: 1/(n-0.5))}
for k, v in cases.items():
    s = slope * v
    out = f'{k:14s} d = {v:+.4f}  shift {s:+.3f}'
    for name, b in (('old step', 137.280), ('branch v', 138.255)):
        out += f' | {name} {b+s:.3f} ({(b+s-data)/err:+.1f} sigma)'
    print(out)
