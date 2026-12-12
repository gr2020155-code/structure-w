"""Р-229: вариант (б) (В-568) на скоплениях X-COP. Правила — clusterb_rules_2026-12-12.md.
python -P -E -X utf8 clusterb_count.py xcop_data"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
src = open(os.path.join(HERE, 'cluster_count.py'), encoding='utf-8').read().split('\ndef analyse(')[0]
exec(compile(src.replace('os.path.dirname(os.path.abspath(__file__))', repr(HERE)), 'cluster_count.py', 'exec'))


def xeff(X, N0):
    return X if N0 is None else X * np.exp(np.minimum(N0 * X, 600)) / (1 + X)


def solve_law(aN, B, N0):
    aN = np.asarray(aN, float); lo = np.log(aN); hi = np.log(3 * aN + 3 * np.sqrt(aN * B))
    for _ in range(100):
        mid = 0.5 * (lo + hi); a = np.exp(mid); f = a * (-np.expm1(-xeff(a / B, N0))) - aN
        lo = np.where(f < 0, mid, lo); hi = np.where(f < 0, hi, mid)
    return np.exp(0.5 * (lo + hi))


def analyse(n, N0, use_stars, col, label):
    B = ASTAR / n; out = {}
    for x in RADII:
        S = [(r, mh if col == 'FORW' else mmed, mg + (ms if use_stars else 0.0)) for c, xx, r, mh, mmed, mg, ms in rows
             if xx == x and np.isfinite(mg) and (np.isfinite(ms) or not use_stars) and np.isfinite(mh if col == 'FORW' else mmed)]
        if len(S) < 3: continue
        r = np.array([t[0] for t in S]) * KPC; mh = np.array([t[1] for t in S]) * MSUN; mb = np.array([t[2] for t in S]) * MSUN
        go = G * mh / r ** 2; gb = G * mb / r ** 2
        freq = {b: (go / (1 - b)) * (-np.expm1(-xeff(go / (1 - b) / B, N0))) / gb - 1 for b in (0.0, 0.3)}
        X = go / B
        Xbar = np.log(-np.log(0.1) * (1 + X) / X) / N0 if N0 else np.full_like(X, np.nan)
        out[x] = dict(N=len(S), X=np.median(X), no=np.median(go / solve_law(gb, B, N0)), lo=np.min(go / solve_law(gb, B, N0)), hi=np.max(go / solve_law(gb, B, N0)),
                      f0=np.median(freq[0.0]), f3=np.median(freq[0.3]), cos=np.median(solve_law((1 + COSMIC) * gb, B, N0) / go), need=np.median(Xbar), times=np.median(Xbar / X))
    print(f'\n{label}:')
    print('   r/R500   N    X     без доматерии (мин…макс)   f_нужн b=0   b=0,3   космич. доля a_пред/g_obs')
    for x, v in out.items():
        print(f"   {x:5.2f}  {v['N']:3d}  {v['X']:5.2f}   {v['no']:6.2f} ({v['lo']:.2f}…{v['hi']:.2f})   {v['f0']:9.2f}  {v['f3']:7.2f}  {v['cos']:10.2f}")
    lows = 0.8 * max(v['f0'] for v in out.values()); ups = 1.2 * min(v['f3'] for v in out.values())
    ok = {x: out[x]['no'] <= 1.3 for x in (0.5, 1.0, 1.5) if x in out}
    vno = 'проходит' if all(ok.values()) else 'частично' if ok.get(1.0) and ok.get(1.5) else 'не проходит'
    vc = {x: 'проходит' if 0.8 * out[x]['f0'] <= COSMIC <= 1.2 * out[x]['f3'] else 'слишком много' if COSMIC > 1.2 * out[x]['f3'] else 'слишком мало' for x in (1.0, 1.5) if x in out}
    print(f'   без доматерии: {vno}; космическая доля: {vc}; одна доля на все радиусы: {"есть" if lows <= ups else "нет"} (нужно от {lows:.2f} до {ups:.2f})')
    if N0: print(f"   сбоку, R500: для μ ≥ 0,9 нужно среднее X за жизнь {out[1.0]['need']:.1f} — в {out[1.0]['times']:.0f} раз больше нынешнего")
    return out


analyse(6.0, None, True, 'FORW', 'Закон E, n = 6 (сверка с Р-219)')
analyse(8.05, 0.19, True, 'FORW', 'ОСНОВНОЙ: вариант (б), N₀ = 0,19, n = 8,05, газ + звёзды')
analyse(8.05, 0.19, False, 'FORW', 'вариант (б), только газ (12 скоплений)')
analyse(8.05, 0.19, True, 'MED', 'вариант (б), медиана пяти способов')
analyse(8.40, 0.15, True, 'FORW', 'вариант (б), N₀ = 0,15, n = 8,40')
