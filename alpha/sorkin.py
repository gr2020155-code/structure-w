"""Share of the stock of change: |Sigma| (B1) or |Sigma|^2 (B2)? Test by multi-path interference (R-163).
Rules: sorkin_rules_2026-11-30.md (committed before the run). Data: sorkin_kauten2017_data.txt (D-99).
usage: python -P -E -X utf8 sorkin.py <sorkin_kauten2017_data.txt>"""
import sys
from itertools import combinations
import numpy as np
from scipy.stats import chi2 as chi2dist
from scipy.optimize import brentq

T, F = {}, {}
for line in open(sys.argv[1], encoding='utf-8'):
    if line.startswith('#') or not line.strip():
        continue
    r = line.strip().split(',')
    if r[0] in ('T1', 'T2'):
        s = float(r[2]); T[(r[0], r[1])] = [(float(r[i]) * s, float(r[i + 1]) * s) for i in (3, 5, 7)]
    elif r[0] == 'F2':
        F[r[1]] = (float(r[2]) + 119.434) / ((119.434 - 6.201) / 10.0)      # volts
p0 = F.pop('0')
P = {k: v - p0 for k, v in F.items()}
paths = 'ABCDE'
print(f'Fig. 2 (laser, V, background {p0:.4f} subtracted): singles ' + ', '.join(f'{k} {P[k]:.3f}' for k in paths)
      + f'; all five {P["ABCDE"]:.3f}\n')

# 1. pair gain R = p_kl / (p_k + p_l)
REL = 0.003
print('1. Pair gain R = p_kl/(p_k + p_l)   [B1: R <= 1 always; B2: R <= 2]')
Rs = []
for k, l in combinations(paths, 2):
    pk, pl, pkl = P[k], P[l], P[k + l]
    R = pkl / (pk + pl); eR = R * REL * np.sqrt(1 + (pk ** 2 + pl ** 2) / (pk + pl) ** 2)
    Rs.append((R, eR))
    print(f'   {k}{l}: R = {R:.3f} ± {eR:.3f}   (B1 excess {(R - 1) / eR:+.0f} sigma)')
Rmin = min(Rs)
print(f'   smallest R = {Rmin[0]:.3f} ± {Rmin[1]:.3f}: B1 off by {(Rmin[0] - 1) / Rmin[1]:.0f} sigma -> '
      f'{"FAIL" if (Rmin[0] - 1) / Rmin[1] > 5 else "pass"}; B2 bound R <= 2: '
      f'{"FAIL" if max((R - 2) / e for R, e in Rs) > 5 else "pass"}\n')

# 2. higher orders: B2 predicts 0 exactly
print('2. Higher-order terms   [B2: kappa_3 = kappa_4 = kappa_5 = 0 exactly]')
c2 = 0.0
for reg in ('classical', 'semiclassical', 'quantum'):
    vals = T[('T2', reg)]; c2 += sum((v / e) ** 2 for v, e in vals)
    print(f'   Table II {reg:13s}: ' + ', '.join(f'k{j} = {v:+.1e} ± {e:.1e} ({v / e:+.2f} sigma)' for j, (v, e) in zip((3, 4, 5), vals)))
pr = chi2dist.sf(c2, 9)
print(f'   B2, Table II: chi2 = {c2:.2f} / 9, probability {pr:.3g} -> {"PASS" if pr >= 0.05 else "FAIL"}')
raw = T[('T1', 'quantum')]; c2r = sum((v / e) ** 2 for v, e in raw)
print(f'   B2, Table I quantum (raw, heralded single photons): chi2 = {c2r:.2f} / 3, probability {chi2dist.sf(c2r, 3):.3g}')
print('   (Table I classical and semi-classical raw values carry the detector nonlinearity; not counted)\n')

# 3. comparison (not counted): family |Sigma|^p with Gaussian phase jitter fitted to the five-path signal
print('3. Comparison (not counted): measure |Sigma|^p, phase jitter sigma fitted to the all-five signal')
rng = np.random.default_rng(1)
Z = rng.standard_normal((200000, 5))


def model(p, sig):
    a = np.array([P[k] for k in paths]) ** (1 / p)
    ph = np.exp(1j * sig * Z)
    def M(sub):
        idx = [paths.index(c) for c in sub]
        return float(np.mean(np.abs((a[idx] * ph[:, idx]).sum(1)) ** p))
    return M


def kappa3(M):
    eps, dl = 0.0, 0.0
    for t in combinations(paths, 3):
        s = ''.join(t)
        pr2 = {''.join(q): M(''.join(q)) for q in combinations(t, 2)}
        p1 = {c: M(c) for c in t}
        eps += M(s) - sum(pr2.values()) + sum(p1.values())
        dl += sum(abs(v - p1[q[0]] - p1[q[1]]) for q, v in pr2.items())
    return eps / dl


k_cl, e_cl = T[('T2', 'classical')][0]
for p in (1.0, 1.5, 1.9, 1.99, 1.999, 2.0, 2.001, 2.01, 2.1):
    f = lambda sg: model(p, sg)('ABCDE') - P['ABCDE']
    try:
        sg = brentq(f, 1e-4, 3.0)
    except ValueError:
        print(f'   p = {p}: five-path signal {P["ABCDE"]:.2f} V cannot be reached (max {model(p, 1e-4)("ABCDE"):.2f} V)'); continue
    M = model(p, sg); k3 = kappa3(M)
    print(f'   p = {p}: sigma = {sg:.3f} rad, predicted <kappa_3> = {k3:+.2e}  (laser corrected {k_cl:+.1e} ± {e_cl:.1e}: '
          f'{(k3 - k_cl) / e_cl:+.1f} sigma)')
# R <= 2^(p-1) must hold for every pair, so the bound comes from the LARGEST R
# (first run, 30.11, used the smallest R by mistake and printed p >= 1.750)
Rmax = max(Rs)
print(f'   pair gain bound (R <= 2^(p-1) for every pair; largest R = {Rmax[0]:.3f} ± {Rmax[1]:.3f}): '
      f'p >= {1 + np.log2(Rmax[0]):.4f} (2 sigma: {1 + np.log2(Rmax[0] - 2 * Rmax[1]):.4f})')
