"""Р-222: шаровые скопления Галактики при А-165. Правила — gc_rules_2026-12-11.md (коммит 7f1e9ef)."""
import math, sys
import numpy as np

G = 6.674e-11; MSUN = 1.989e30; PC = 3.0857e16; KPC = 1e3 * PC; MPC = 1e6 * PC
C = 2.998e8; H0 = 73.5e3 / MPC; ASTAR = C * H0
VC = 229e3; M_MW = 7.0e10; RHO_BAR = 4.1e10
FLOOR = 0.05


def solve(aN, a0, g=0.0):
    lo = aN; hi = aN / (-math.expm1(-(aN + g) / a0))
    for _ in range(200):
        mid = math.sqrt(lo * hi)
        if mid * (-math.expm1(-(mid + g) / a0)) > aN:
            hi = mid
        else:
            lo = mid
    return math.sqrt(lo * hi)


def g_inside(R):
    return VC ** 2 / (max(R, 0.5) * KPC)


def g_outside(R, a0):
    Rdef = (3 * M_MW / (4 * math.pi * RHO_BAR)) ** (1 / 3) * 1e3
    if R > Rdef:
        return 0.0
    return solve(G * M_MW * MSUN / (R * KPC) ** 2, a0)


def read_combined(path):
    out, bad = {}, []
    for l in open(path, encoding='utf-8', errors='replace'):
        if l.startswith('#') or not l.strip():
            continue
        t = l.split()
        # исправление разбора после первого запуска: имя — первое поле (с «_» вместо пробелов), далее 36 или 33 числа (у 105 строк нет трёх столбцов вращения)
        if len(t) not in (34, 37):
            bad.append(l.strip()[:40]); continue
        name = t[0].replace('_', ' '); v = t[1:]
        try:
            R_GC = float(v[4]); mass = float(v[8]); ml = float(v[12]); rh = float(v[15])
        except ValueError:
            bad.append(name); continue
        out[name] = dict(R=R_GC, mass=mass, ml=ml, rh=rh)
    return out, bad


def read_rv(path):
    prof, bad = {}, []
    for l in open(path, encoding='utf-8', errors='replace'):
        if l.startswith('#') or not l.strip():
            continue
        t = l.split()
        if len(t) < 6:
            bad.append(l.strip()[:40]); continue
        typ = t[-1]; name = ' '.join(t[:-5])
        try:
            r, s, ep, em = (float(x) for x in t[-5:-1])
        except ValueError:
            bad.append(l.strip()[:40]); continue
        prof.setdefault(name, []).append((r, s, ep, em, typ))
    return prof, bad


def build(comb, prof):
    objs, drop = [], []
    for name, c in comb.items():
        bins = [b for b in prof.get(name, []) if b[4] == 'RV']
        if not bins:
            drop.append((name, 'нет RV')); continue
        if not (c['mass'] > 0 and c['ml'] > 0 and c['rh'] > 0):
            drop.append((name, 'нет массы/M/L/rh')); continue
        w = np.array([1 / (0.5 * (b[2] + b[3])) ** 2 for b in bins]); s2 = np.array([b[1] ** 2 for b in bins])
        sig = math.sqrt(float(np.sum(w * s2) / np.sum(w))); es = 1 / math.sqrt(float(np.sum(w)))
        if not sig > 0 or es / sig >= 0.5:
            drop.append((name, 'σ ≤ 0 или e/σ ≥ 0,5')); continue
        objs.append(dict(name=name, R=c['R'], L=c['mass'] / c['ml'], rh=c['rh'], s=sig, es=es, nb=len(bins)))
    return objs, drop


def predict(o, model, n=6.0, ups=2.0, rin=20.0, rout=30.0):
    a0 = ASTAR / n
    r12 = 4 / 3 * o['rh'] * PC
    aN = G * ups * o['L'] * MSUN / 2 / r12 ** 2
    R = o['R']
    if model == 'N':
        a = aN
    else:
        inside = R < rin
        gin = g_inside(R) if inside else g_outside(R, a0)
        if model == 'A165':
            g = g_inside(R) if R < rin else 0.0
        elif model == 'C':
            g = gin
        else:  # E-все
            g = 0.0
        a = solve(aN, a0, g)
    return math.sqrt(a * r12 / 3) / 1e3, aN


def stats(objs, model, **kw):
    r, w = [], []
    for o in objs:
        sp = predict(o, model, **kw)[0]
        rr = math.log10(o['s'] / sp); e = o['es'] / (o['s'] * math.log(10))
        r.append(rr); w.append(1 / (e * e + FLOOR ** 2))
    r = np.array(r); w = np.array(w)
    return dict(chi2=float(np.sum(w * r * r)), med=float(np.median(r)) if len(r) else float('nan'), N=len(r))


def groups(objs, rin, rout, n=6.0, ups=2.0):
    a0 = ASTAR / n
    g = {}
    for o in objs:
        aN = predict(o, 'N', n=n, ups=ups)[1]
        side = 'внутри' if o['R'] < rin else 'снаружи' if o['R'] > rout else None
        if side is None:
            continue
        sp = 'медленные' if aN < a0 else 'быстрые'
        g.setdefault((side, sp), []).append(o)
    return g


def verdict(gr, **kw):
    so = gr.get(('снаружи', 'медленные'), [])
    if len(so) < 3:
        return 'мало данных', None
    E, Cc, N = stats(so, 'E', **kw), stats(so, 'C', **kw), stats(so, 'N', **kw)
    if E['chi2'] <= Cc['chi2'] - 4 and E['chi2'] <= N['chi2'] - 4 and abs(E['med']) <= 0.1:
        return 'поддерживает А-165', (E, Cc, N)
    if E['chi2'] - min(Cc['chi2'], N['chi2']) >= 4:
        return 'против А-165', (E, Cc, N)
    return 'не различить', (E, Cc, N)


def main(ct, rv):
    comb, b1 = read_combined(ct); prof, b2 = read_rv(rv)
    print(f'combined_table: {len(comb)} скоплений, не разобрано {len(b1)} {b1[:5]}')
    print(f'rv.dat: {len(prof)} скоплений, полос {sum(len(v) for v in prof.values())}, не разобрано {len(b2)} {b2[:5]}')
    nm = set(prof) - set(comb)
    print(f'имена из rv.dat без пары в combined_table: {len(nm)} {sorted(nm)[:10]}')
    objs, drop = build(comb, prof)
    from collections import Counter
    print(f'отобрано {len(objs)}; отброшено: {dict(Counter(w for _, w in drop))}')
    print()
    print('Поштучно (n = 6, Υ = 2), медленные (a_N < a₀) и все снаружи 20 кпк; σ в км/с:')
    print(f"{'имя':14s} {'R_GC':>6s} {'logL':>5s} {'rh,пк':>6s} {'a_N/a₀':>7s} {'σ_obs':>11s} {'N':>6s} {'А-165':>6s} {'C':>6s} {'E':>6s}  r_N    r_A165  r_C    r_E")
    a0 = ASTAR / 6
    for o in sorted(objs, key=lambda o: -o['R']):
        sN, aN = predict(o, 'N')
        if not (aN < a0 or o['R'] > 20):
            continue
        sA, sC, sE = predict(o, 'A165')[0], predict(o, 'C')[0], predict(o, 'E')[0]
        print(f"{o['name'][:14]:14s} {o['R']:6.1f} {math.log10(o['L']):5.2f} {o['rh']:6.1f} {aN / a0:7.3f} {o['s']:5.2f}±{o['es']:<4.2f} {sN:6.2f} {sA:6.2f} {sC:6.2f} {sE:6.2f}  "
              f"{math.log10(o['s'] / sN):+.2f}  {math.log10(o['s'] / sA):+.2f}  {math.log10(o['s'] / sC):+.2f}  {math.log10(o['s'] / sE):+.2f}")
    print()
    res = {}
    for title, kw, rin, rout in (('Основной: n = 6, Υ = 2, границы 20/30 кпк', {}, 20, 30), ('Υ = 1,5', dict(ups=1.5), 20, 30), ('Υ = 2,5', dict(ups=2.5), 20, 30),
                                 ('n = 2π', dict(n=2 * math.pi), 20, 30), ('границы 15/25', {}, 15, 25), ('границы 25/40', {}, 25, 40)):
        gr = groups(objs, rin, rout, **kw)
        kw2 = dict(kw, rin=rin, rout=rout)
        print(f'== {title}')
        for key in (('снаружи', 'медленные'), ('снаружи', 'быстрые'), ('внутри', 'медленные'), ('внутри', 'быстрые')):
            grp = gr.get(key, [])
            line = f'  {key[0]:7s} {key[1]:9s} N={len(grp):3d}'
            for mdl in ('A165', 'C', 'E', 'N'):
                s = stats(grp, mdl, **kw2)
                line += f' | {mdl}: χ²={s["chi2"]:7.1f} мед={s["med"]:+.2f}'
            print(line)
        allg = [o for v in gr.values() for o in v]
        line = f'  все в группах N={len(allg):3d}'
        for mdl in ('A165', 'C', 'E', 'N'):
            s = stats(allg, mdl, **kw2)
            line += f' | {mdl}: χ²={s["chi2"]:7.1f} мед={s["med"]:+.2f}'
        print(line)
        v, d = verdict(gr, **kw2)
        print(f'  Вердикт по медленным снаружи: {v}')
        res[title] = v
    print('Итог по вариантам:', res)


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
