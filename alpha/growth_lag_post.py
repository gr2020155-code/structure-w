"""AFTER the count R-210 (disclosed, not in the rules): excess E of SPARC points whose lag is not below the lag at Earth's orbit.
usage: python -P -E -X utf8 growth_lag_post.py <sparc dir>"""
import sys, runpy, io, contextlib
import numpy as np
buf = io.StringIO()
with contextlib.redirect_stdout(buf):
    ns = runpy.run_path('growth_lag.py', run_name='__main__')
E, LDB, LDO = ns['E'], ns['LDB'], ns['LDO']; d_ss = ns['d_sun'] + ns['d_mw']
for tag, L in (('delta_obs', LDO), ('delta_bar', LDB)):
    m = L >= np.log10(d_ss)
    print(f'{tag} >= {d_ss:.2e} (Earth orbit): {m.sum()} points; median E {np.median(E[m]):+.3f} dex (x{10**np.median(E[m]):.3f}), '
          f'quartiles {np.percentile(E[m], 25):+.3f}..{np.percentile(E[m], 75):+.3f}')
print('Solar System: extra pull at planets <~1e-13 m/s^2 at a_N ~ 6.6e-5 (Saturn): relative < ~1.5e-9, E < ~7e-10 dex (memory, to verify)')
