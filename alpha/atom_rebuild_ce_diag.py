# сведения после счёта: почему (а) у Ce3+ 6p = +4017 см⁻¹ — по частям (З и цепочка), при λ0 = 0,1 и 0,03; 6s — для сравнения
import sys, time
sys.argv = ['atom_rebuild.py', '2500', 'none']
import os; here = os.path.dirname(os.path.abspath(__file__))
__file__ = here + '/atom_rebuild.py'
exec(open(__file__, encoding='utf-8').read())
Z, core = 58, cores['Xe']
t0 = time.time()
q, Ef, ph_f, itf, cf, bas, ov = prepare(Z, core)
lab = lambda i, l: f'{i + l + 1}{"spdfghik"[l]}'
print('ядро:', ', '.join(f'{lab(sorted([u for u in core if u[1] == t[1]]).index(t), t[1])} {Ef[t]:.3f}' for t in sorted(core, key=lambda t: Ef[t])[-4:]), flush=True)
for l in range(4):
    e, V, nocc = bas[l]
    print(f'  ℓ={l}: пустые места ниже 0', ', '.join(f'{lab(i, l)} {e[i]:.3f}' for i in range(nocc, len(e)) if e[i] < 0), flush=True)
ecut, lmax, ec, kc = SET_R
states = [(6, 1), (6, 0)]
v = {}
for st in states:
    e, V, nocc = bas[st[1]]
    v[st] = (V[:, st[0] - st[1] - 1] / np.sqrt(h), e[st[0] - st[1] - 1])
res = {}
for lam in (0.0, 0.1, -0.1, 0.03, -0.03):
    t1 = time.time()
    if lam == 0.0:
        El, phl, basl = Ef, ph_f, bas
    else:
        sc = speed_core(Z, core, q, Ef, ph_f, bas, lam, ET)
        El, phl, basl = system_lam(Z, core, q, sc, lam)
    chs = build_set(core, El, phl, basl, ec, kc, lmax)[0]
    for st in states:
        E_, dE_, G_, (Ez, Ec) = sigma_form(core, El, phl, basl, st[1], v[st][0], v[st][1], chs, grad=False, ecut=ecut, lmax=lmax, ec=ec)
        res[(lam, st)] = (E_, Ez, Ec)
    if lam != 0.0:
        e1 = basl[1][0]
        print(f'λ {lam:+.2f}: места p ниже 0 — ' + ', '.join(f'{lab(i, 1)} {e1[i]:.4f}' for i in range(len(e1)) if e1[i] < 0) +
              '; f ниже 0 — ' + ', '.join(f'{lab(i, 3)} {basl[3][0][i]:.4f}' for i in range(len(basl[3][0])) if basl[3][0][i] < 0), flush=True)
    print(f'λ {lam:+.2f}: ' + '; '.join(f'{st[0]}{"spdf"[st[1]]} Σ {res[(lam, st)][0] * HC:+.1f} (З {res[(lam, st)][1] * HC:+.1f}, цепочка {res[(lam, st)][2] * HC:+.1f})' for st in states) + f'; {time.time() - t1:.0f} с', flush=True)
    del chs
for st in states:
    for l0 in (0.1, 0.03):
        a = [(res[(l0, st)][k] - res[(-l0, st)][k]) / (2 * l0) * HC for k in range(3)]
        print(f'{st[0]}{"spdf"[st[1]]}: (а) при λ0 = {l0}: всего {a[0]:+.1f}, З {a[1]:+.1f}, цепочка {a[2]:+.1f} см⁻¹', flush=True)
print(f'{time.time() - t0:.0f} с')
