# Уровни водорода по прочтениям перехода (правила: atom_levels_rules_2026-12-08.md)
import math
al = 1/137.035999

def iota(b): return math.sqrt(1 - b*b)

def omi(b): return b*b/(1 + iota(b))   # 1 - ι без потери точности

def solve(C):
    # β/(ι(1-ι)) = C на ветви малых β (функция убывает), бисекция
    f = lambda b: b/(iota(b)*omi(b)) - C
    lo, hi = 1e-12, 0.5
    assert f(lo) > 0 and f(hi) < 0
    for _ in range(200):
        mid = (lo + hi)/2
        if f(mid) > 0: lo = mid
        else: hi = mid
    return (lo + hi)/2

def reading(name, n):
    # возвращает β, k, L/N
    if name == 'Ч1':
        b = al; k = 1; LN = b*k/(iota(b)*omi(b))
    elif name == 'Ч2':   # m = 2, k = n: β k/(ι(1-ι)) = 2/α
        k = n; b = solve(2/(al*k)); LN = 2/al
    elif name == 'Ч3':   # k = 1, m = 2n: β/(ι(1-ι)) = 2n/α
        k = 1; b = solve(2*n/al); LN = 2*n/al
    elif name == 'Ч4':   # β = α/n, k = n
        k = n; b = al/n; LN = b*k/(iota(b)*omi(b))
    return b, k, LN

def eps(name, n):
    b, k, LN = reading(name, n)
    return omi(b)

c_cm = 29979245800.0
E_ion = 109678.77174          # см^-1
n_air = 1.000277
data = [  # (n1, n2, величина, тип)
    (1, 2, 2466061413187e3, 'Гц'),
    (1, 2, 121.567, 'нм вак'),
    (2, 3, 656.28, 'нм возд'),
    (2, 4, 486.13, 'нм возд'),
    (2, 5, 434.05, 'нм возд'),
]
names = ['Ч1', 'Ч2', 'Ч3', 'Ч4']
print('Линия      данные            ' + '  '.join(f'{x:>18}' for x in names))
ok = {x: True for x in names}
for n1, n2, val, kind in data:
    row = []
    for x in names:
        e1 = eps(x, 1)
        wn = E_ion*(eps(x, n1) - eps(x, n2))/e1   # см^-1
        if kind == 'Гц': pred = wn*c_cm
        elif kind == 'нм вак': pred = 1e7/wn if wn > 0 else float('nan')
        else: pred = 1e7/wn/n_air if wn > 0 else float('nan')
        if wn <= 0 or not math.isfinite(pred):
            row.append(f'{"нет (" + format(wn, ".0f") + ")":>18}'); ok[x] = False
        else:
            d = pred/val - 1
            if abs(d) > 1e-4: ok[x] = False
            row.append(f'{pred:12.6g} {d:+.0e}')
    print(f'{n2}->{n1} {kind:7} {val:16.10g}  ' + '  '.join(row))
print()
for x in names: print(x, 'проходит' if ok[x] else 'не проходит')
print()
print('Фаза по переходу p·L/h (циклов) и петля в обходах (L/N/m), n = 1..4')
for x in ['Ч3', 'Ч4']:
    out = []
    for n in range(1, 5):
        b, k, LN = reading(x, n)
        g = 1/iota(b)
        m = 2*n if x == 'Ч3' else 2
        out.append(f'n={n}: фаза {g*b*LN:.5f}, петля {LN/m*al:.5f}/α, β·n/α {b*n/al:.6f}')
    print(x, '; '.join(out))
