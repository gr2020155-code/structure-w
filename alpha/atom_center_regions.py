# После atom_center.py (раскрыто: диагностика после счёта, правил вывода нет).
# В поле П3: сколько разрешённых частей у ямы на уровне замыкания (Ш2, Ш4) для p, d, f, и отношение глубины к волновой.
import sys
src = open('atom_center.py', encoding='utf-8').read().split('# ---------- счёт ----------')[0]
exec(src)
qch = {'Na': 1, 'K': 1, 'Ca+': 2, 'Sc2+': 3, 'Ti3+': 4, 'Rb': 1, 'Sr+': 2, 'Y2+': 3, 'Zr3+': 4,
       'Cs': 1, 'Ba+': 2, 'La2+': 3, 'Ce3+': 4}
for sys_, (Z, cname, lev, lim) in data.items():
    uq, nq, Eq, Wq, itq, convq = scf_wave(Z, cores[cname])
    Vq = -Z / rq + sum(nq[t] * uq[t] for t in cores[cname])
    Vr = -Z / r + sum(nq[t] * to_r(uq[t], 1 / r) for t in cores[cname])
    cells = []
    for k, l in outer[cname]:
        if l == 0:
            continue
        g = level(Vr, k, l, 'Ш2')
        ew = wave(Vq, k, l, g * 1.001)[0]
        eh = -qch[sys_] ** 2 / (2 * k * k)
        part = []
        for c in ('Ш2', 'Ш4'):
            e = level(Vr, k, l, c)
            M, _ = Mg(l, c)
            nreg = len(action(e, Vr, M)[1])
            dw = (ew - eh) * HC
            dc = (e - eh) * HC
            part.append(f'{c} частей {nreg}, ' + (f'{dc / dw:.3f}' if abs(dw) > 1000 else f'{dc - dw:+.0f}см'))
        cells.append(f'{k}{letters[l]}: ' + '; '.join(part))
    print(f'{sys_:5s} ' + ' | '.join(cells), flush=True)
