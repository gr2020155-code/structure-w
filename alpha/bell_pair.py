"""Bell numbers in W: separate fields (P1) or one common field of the pair (P2)? (R-164)
Rules: bell_pair_rules_2026-11-30.md (committed before the run). Data: bell_weihs1998_data.txt (D-100).
usage: python -P -E -X utf8 bell_pair.py <bell_weihs1998_data.txt>"""
import sys
import numpy as np
from scipy.integrate import quad

D = {}
for line in open(sys.argv[1], encoding='utf-8'):
    if line.startswith('#') or not line.strip():
        continue
    r = line.strip().split(','); D[r[0]] = [float(x) for x in r[1:]]
S_m, e_m = D['S']; V = D['V'][0]; a, a2, b, b2 = np.radians(D['angles_deg'])


def E_P1(al, be):
    # each photon: share through its analyzer = cos^2(projection); second loop turned by 90 deg; lambda uniform
    f = lambda lam: np.cos(2 * (al - lam)) * np.cos(2 * (be - lam - np.pi / 2))
    return quad(f, 0, np.pi)[0] / np.pi


def E_P2(al, be):
    # one common Sigma of the pair: two loops at a right angle; outcome s = +1 (along axis), -1 (across)
    def proj(ang, s):
        return np.array([np.cos(ang), np.sin(ang)]) if s > 0 else np.array([-np.sin(ang), np.cos(ang)])
    e = 0.0
    for s in (1, -1):
        for t in (1, -1):
            u, w = proj(al, s), proj(be, t)
            amp = (u[0] * w[1] - u[1] * w[0]) / np.sqrt(2)          # common field: H1 V2 - V1 H2
            e += s * t * amp ** 2
    return e


def S(E):
    return abs(E(a, b) - E(a, b2) + E(a2, b) + E(a2, b2))


print(f'Data (D-100): S = {S_m} ± {e_m}, visibility V = {V} (error taken ±0.01 by the rules)\n')
for name, E in (('P1: separate fields', E_P1), ('P2: one common field (A-45)', E_P2)):
    s0 = S(E); s = s0 * V; sig = np.hypot(e_m, s * 0.01 / V); z = (S_m - s) / sig
    verdict = 'PASS' if abs(z) <= 3 else ('FAIL' if abs(z) > 5 else 'undecided')
    print(f'{name}: E(0,22.5) = {E(a, b):+.4f}; S (V = 1) = {s0:.4f}; S (V = {V}) = {s:.4f}; '
          f'data - branch = {z:+.1f} sigma -> {verdict}')
print('\nfor reference: 2*sqrt(2) =', round(2 * np.sqrt(2), 4), '; local bound (CHSH) = 2')
