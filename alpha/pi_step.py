"""Small pi at the step: step length, screening rings, source - rules: pi_step_rules_2026-12-04.md (R-177).
Run: python -I -X utf8 pi_step.py   (pure python)"""
from math import pi, sqrt, log
base, err, data, q0 = 137.280, 0.130, 137.036, 0.12289
slope = 2 / (3 * pi) * 8                      # per e-fold: kappa * sum Nc Q^2
inv_s = 1 / q0**2
ok = 0; n = 0
print(f'slope per e-fold {slope:.4f}; 1/q0^2 = {inv_s:.3f}')
for p in (1.0, 2.0, 2.3454, 3.0):
    d_step = -slope * log(sqrt(p / pi))
    for S in (0, 1):
        d_ring = S * slope * (pi / p - 1) / 2
        for k in (0, 0.5, 1, 2):
            d_src = inv_s * ((p / pi)**k - 1)
            v = base + d_step + d_ring + d_src; dev = (v - data) / err; n += 1
            passed = abs(v - data) <= 2 * err; ok += passed
            print(f'p={p:<6} S{S} k={k:<3}: step {d_step:+.3f} rings {d_ring:+.3f} source {d_src:+8.3f}  1/alpha = {v:8.3f} ({dev:+7.1f} sigma) {"PASS" if passed else "FAIL"}')
print(f'passed: {ok} of {n}')
print('\nbackward search (not counted): k needed for exact 137.036')
for p in (1.0, 2.0, 2.3454, 3.0):
    for S in (0, 1):
        rest = base - slope * log(sqrt(p / pi)) + S * slope * (pi / p - 1) / 2
        ratio = 1 + (data - rest) / inv_s
        print(f'p={p:<6} S{S}: k = {log(ratio) / log(p / pi):.4f}')
