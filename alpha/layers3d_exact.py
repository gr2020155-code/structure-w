"""Added after the main run (disclosed): for all-different directions the asymptote is known exactly,
c = 3/4 (S ~ (2 pi^2/3) n^2, M ~ (pi^2/2) n for isotropic random planes), and many more centres are used.
Run: python -X utf8 -B layers3d_exact.py"""
import math, time
import numpy as np
src = open('layers3d.py', encoding='utf-8').read()
exec(src[:src.index('# cubic, exact')])
NMAX, PLANES, C = 34, 290, 0.75

def d_exact(w, lo):
    n = np.arange(lo, NMAX + 1.0); y = n * w[lo:] / C - 1
    A = np.stack([1 / n, 1 / n ** 2], 1); b, e = np.linalg.lstsq(A, y, rcond=None)[0]
    k = np.arange(1, NMAX + 1.0)
    z2 = math.pi ** 2 / 6 - (1 / k ** 2).sum(); z3 = 1.2020569031595943 - (1 / k ** 3).sum()
    return GAMMA + (w[1:] / C - 1 / k).sum() + b * z2 + e * z3, b, e

allS, allM = [], []; t = time.time()
for seed in range(101, 113):
    T, x, nbr = build(0, PLANES, seed)
    S, M, worst = counts(T, x, nbr, 100, NMAX, seed); assert worst < 0.97
    allS.append(S); allM.append(M)
    w = np.zeros(NMAX + 1); w[1:] = M[1:] / S[1:]
    print(f'seed {seed}: d(n>=1) = {d_exact(w, 8)[0]:+.3f}; free c = {constant(w, 8, NMAX)[1]:.4f}; n w(n)/c at 20, 34: {20*w[20]/C:.3f}, {34*w[34]/C:.3f}', flush=True)
S = np.mean(allS, 0); M = np.mean(allM, 0); w = np.zeros(NMAX + 1); w[1:] = M[1:] / S[1:]
print('S(1..6) =', np.round(S[1:7], 2), ' M(1..6) =', np.round(M[1:7], 2))
print('n w(n)/c:', ' '.join(f'{n}:{n*w[n]/C:.3f}' for n in (1, 2, 3, 4, 6, 8, 12, 16, 20, 26, 34)))
print(f'S(34)/(2pi^2/3 34^2) = {S[34]/(2*math.pi**2/3*34**2):.3f}; M(34)/(pi^2/2 34) = {M[34]/(math.pi**2/2*34):.3f}')
print('free fit c (8..34):', round(float(constant(w, 8, NMAX)[1]), 4))
per = []
for s_, m_ in zip(allS, allM):
    ww = np.zeros(NMAX + 1); ww[1:] = m_[1:] / s_[1:]; per.append([d_exact(ww, lo)[0] for lo in (5, 8, 14)])
per = np.array(per)
for i, lo in enumerate((5, 8, 14)):
    print(f'window {lo}..34: mean d = {per[:,i].mean():+.3f} +- {per[:,i].std(ddof=1)/len(per)**0.5:.3f} (seed spread {per[:,i].std(ddof=1):.3f}); pooled {d_exact(w, lo)[0]:+.3f}')
d = d_exact(w, 8)[0]
for tag, v in (('n>=1', d), ('n>=2', d - w[1] / C)):
    for lab, base in (('old step', 137.280), ('branch v', 138.255)):
        r = base + SLOPE * v; print(f'{tag} d = {v:+.3f} {lab}: 1/alpha = {r:.3f} ({(r-137.036)/0.130:+.1f} sigma)')
print(f'{time.time()-t:.0f} s')
