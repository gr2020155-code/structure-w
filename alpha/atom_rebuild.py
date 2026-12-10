# Второй порядок на перестроенной системе целиком (В-530). Правила: atom_rebuild_rules_2026-12-10.md.
# Ядро, сетка, места, второй порядок Р-203 (З) и цепочка Р-205 (Ш) — как в atom_delay.py и atom_screen2.py;
# поправка на скорость у внутренних петель и перестройка внутренней части — как в atom_speed.py (Р-206).
#
# Σ — второй порядок Ш (З полным набором + разность цепочки), как квадратичная форма петли φ при закреплённых знаменателях:
#   E(φ) = ⟨φ|Σ(ε_v)|φ⟩;  градиент G = ∂E/∂φ = 2·Σ|φ⟩;  ⟨w|Σ|v⟩ = ½ Σ_x φ_w(x) G(x).
# Добавки к С (Р-206):
#   (в) петля решается со вторым порядком: −Σ_w |⟨w|Σ|v⟩|² / (ε_w − ε_v) по пустым местам канала, w ≠ v;
#       и зависимость Σ от энергии самого места (место глубже на Σ_vv): + Σ_vv · ∂Σ_vv/∂ε;
#   (а + б) поправка на скорость у всей системы, первым порядком по α²: d/dλ Σ_vv(λ) центральной разностью,
#       где внутренняя часть, места всех ℓ и сама петля v(λ) с уровнем ε_v(λ) — из F(λ) + λ·h_ск (как Р-206).
import sys, os, time, re
import numpy as np

ARGV = list(sys.argv)
N_ARG = sys.argv[1] if len(sys.argv) > 1 else '2500'
MODE_W = sys.argv[2] if len(sys.argv) > 2 else 'all'
ONLY_W = sys.argv[3].split(',') if len(sys.argv) > 3 and sys.argv[3] != '-' else None
ET = 5000.0      # верх набора для перестройки (как Р-206)
LAM0 = 0.1       # шаг по λ (как Р-206)
here = os.path.dirname(os.path.abspath(__file__))
sys.argv = ['atom_screen2.py', N_ARG, 'none', '-', '100', '9']
exec(open(os.path.join(here, 'atom_screen2.py'), encoding='utf-8').read())
ECUT_FULL, LMAX_FULL = ECUT, LMAX


# ---------- из atom_speed.py (Р-206), без изменений ----------
def fock_c(Z, l, core, ph, q):
    Vd = -Z / rr + sum(q[t] * u_of_phi(ph[t]) for t in core)
    F = np.zeros((N, N))
    i = np.arange(N)
    F[i, i] = diag_of(l, Vd)
    F[i[:-1], i[1:]] = OFF
    F[i[1:], i[:-1]] = OFF
    lmax = max(t[1] for t in core)
    for kk in range(0, l + lmax + 1):
        rows = [np.sqrt((2 * t[1] + 1) * tj2(l, kk, t[1]) * h) * B * ph[t] for t in core if (2 * t[1] + 1) * tj2(l, kk, t[1]) > 0]
        if rows:
            Am = np.array(rows)
            F -= (Am.T @ Am) * gk(kk)
    return F


def wmat(P, l):
    w = (2 * P - np.roll(P, 1, 0) - np.roll(P, -1, 0)) / h ** 2 + (l + 0.5) ** 2 * P
    w[0] = (2 * P[0] - P[0] * np.exp(-(l + 0.5) * h) - P[1]) / h ** 2 + (l + 0.5) ** 2 * P[0]
    w[-1] = (2 * P[-1] - P[-2]) / h ** 2 + (l + 0.5) ** 2 * P[-1]
    return w


def hsk(Vs, l, Z, rho4):
    W = wmat(Vs, l)
    M = -AL ** 2 / 8 * (W.T @ (W / (rr ** 2)[:, None]))
    M -= AL ** 2 / 8 * (Vs.T @ (Vs * (B * rho4)[:, None]))
    if l == 0:
        R0 = Vs[0] / np.sqrt(h) / np.sqrt(rr[0]) * (1 + Z * rr[0])
        M += AL ** 2 / 8 * Z * np.outer(R0, R0)
    return (M + M.T) / 2


def subspace(bas, l, Et):
    e, V, nocc = bas[l]
    keep = (np.arange(len(e)) < nocc) | (e < Et)
    return V[:, keep], int(nocc)


def speed_core(Z, core, q, Ef, ph_f, bas, lam, Et, relax=True, tol=1e-11, maxit=400):
    rho4 = sum(q[t] * ph_f[t] ** 2 for t in core) / rr
    ls = sorted(set(t[1] for t in core))
    Sb = {l: subspace(bas, l, Et) for l in range(LMAX + 1)}
    Hs = {l: hsk(Sb[l][0], l, Z, rho4) for l in Sb}
    ph, E = dict(ph_f), dict(Ef)
    Fold, it, dE = {}, 0, 0.0
    for it in range(maxit):
        newph, dE = {}, 0.0
        for l in ls:
            Vs = Sb[l][0]
            Fm = Vs.T @ fock_c(Z, l, core, ph, q) @ Vs + lam * Hs[l]
            Fm = (Fm + Fm.T) / 2
            if l in Fold:
                Fm = 0.5 * Fm + 0.5 * Fold[l]
            Fold[l] = Fm
            e, C = np.linalg.eigh(Fm)
            for i, t in enumerate(sorted([t for t in core if t[1] == l])):
                v = Vs @ C[:, i] / np.sqrt(h)
                if h * np.sum(B * v * ph_f[t]) < 0:
                    v = -v
                newph[t] = v
                dE = max(dE, abs(e[i] - E[t]) / abs(e[i]))
                E[t] = e[i]
        ph = newph
        if not relax:
            break
        if it > 1 and dE < tol:
            break
    return dict(ph=ph, E=E, Sb=Sb, Hs=Hs, it=it, dE=dE)


# ---------- система при λ: внутренняя часть, места всех ℓ (и петля v) из F_ℓ(λ) + λ·h_ск ----------
def system_lam(Z, core, q, sc, lam):
    basl, phl, El = {}, {}, {}
    for l in range(LMAX + 1):
        Vs, nocc = sc['Sb'][l]
        Fm = Vs.T @ fock_c(Z, l, core, sc['ph'], q) @ Vs + lam * sc['Hs'][l]
        e, C = np.linalg.eigh((Fm + Fm.T) / 2)
        basl[l] = (e, Vs @ C, nocc)
        for i, t in enumerate(sorted([t for t in core if t[1] == l])):
            v = basl[l][1][:, i] / np.sqrt(h)
            phl[t] = v if h * np.sum(B * v * sc['ph'][t]) > 0 else -v
            El[t] = e[i]
    return El, phl, basl


# ---------- З: второй порядок Р-203 как квадратичная форма петли φ (энергия ε закреплена) ----------
def z_form(core, Ef, ph_f, bas, lv, phv, ev, grad=True):
    """E = d + x + e2 Р-203 (с задержкой) для петли phv при энергии ev; dE/dε; G = ∂E/∂φ"""
    Bv = B * phv
    E = dE = 0.0
    G = np.zeros(N)
    vs = {l: virt(bas, l) for l in range(LMAX + 1)}
    Xv = {l: (vs[l][1] * Bv[:, None]).T for l in range(LMAX + 1)}
    for a in core:
        la, ea = a[1], Ef[a]
        Bpa = B * ph_f[a]
        Ps = {}
        for l in range(LMAX + 1):
            for k in range(abs(l - la), l + la + 1, 2):
                Ps[(l, k)] = gk(k) @ (vs[l][1] * Bpa[:, None])
        for lr in range(LMAX + 1):
            er, Vr = vs[lr]
            for ls in range(LMAX + 1):
                kd, ke, Cd, Cx = coef1(lv, la, lr, ls)
                if not kd:
                    continue
                es, Vs = vs[ls]
                iD = 1.0 / (ev + ea - er[:, None] - es[None, :])
                Rd = [h * (Xv[lr] @ Ps[(ls, k)]) for k in kd]
                Re = [h * (Ps[(lr, k)].T @ Xv[ls].T) for k in ke]
                dRd = [np.zeros_like(iD) for _ in kd]
                dRe = [np.zeros_like(iD) for _ in ke]
                num = np.zeros_like(iD)
                for i in range(len(kd)):
                    for j in range(len(kd)):
                        if abs(Cd[i, j]) > 1e-12:
                            num += Cd[i, j] * Rd[i] * Rd[j]
                            dRd[i] += 2 * Cd[i, j] * Rd[j]
                    for j in range(len(ke)):
                        if abs(Cx[i, j]) > 1e-12:
                            num -= Cx[i, j] * Rd[i] * Re[j]
                            dRd[i] -= Cx[i, j] * Re[j]
                            dRe[j] -= Cx[i, j] * Rd[i]
                E += float(np.sum(num * iD))
                dE -= float(np.sum(num * iD ** 2))
                if grad:
                    for i, k in enumerate(kd):
                        G += h * B * np.einsum('xr,xr->x', Vr, Ps[(ls, k)] @ (dRd[i] * iD).T)
                    for j, k in enumerate(ke):
                        G += h * B * np.einsum('xs,xs->x', Vs, Ps[(lr, k)] @ (dRe[j] * iD))
    # занятое место (E2)
    for a in core:
        for b in core:
            la, lb = a[1], b[1]
            for ls in range(LMAX + 1):
                kd, ke, Cd, Cx = coef2(lv, la, lb, ls)
                if not kd:
                    continue
                es, Vs = vs[ls]
                iD = 1.0 / (Ef[a] + Ef[b] - ev - es)
                Qb = {k: gk(k) @ (Vs * (B * ph_f[b])[:, None]) for k in kd}
                Qa = {k: gk(k) @ (Vs * (B * ph_f[a])[:, None]) for k in ke}
                Rd = [h ** 1.5 * ((B * phv * ph_f[a]) @ Qb[k]) for k in kd]
                Re = [h ** 1.5 * ((B * phv * ph_f[b]) @ Qa[k]) for k in ke]
                num = np.zeros(len(es))
                cR = [np.zeros(len(es)) for _ in kd]
                cE = [np.zeros(len(es)) for _ in ke]
                for i in range(len(kd)):
                    for j in range(len(kd)):
                        if abs(Cd[i, j]) > 1e-12:
                            num += Cd[i, j] * Rd[i] * Rd[j]
                            cR[i] += 2 * Cd[i, j] * Rd[j]
                    for j in range(len(ke)):
                        if abs(Cx[i, j]) > 1e-12:
                            num -= Cx[i, j] * Rd[i] * Re[j]
                            cR[i] -= Cx[i, j] * Re[j]
                            cE[j] -= Cx[i, j] * Rd[i]
                E += -float(np.sum(num * iD))
                dE += -float(np.sum(num * iD ** 2))
                if grad:
                    for i, k in enumerate(kd):
                        G -= h ** 1.5 * B * ph_f[a] * (Qb[k] @ (cR[i] * iD))
                    for j, k in enumerate(ke):
                        G -= h ** 1.5 * B * ph_f[b] * (Qa[k] @ (cE[j] * iD))
    return E, dE, G


# ---------- разность цепочки Р-205 как квадратичная форма петли φ ----------
def c_form(core, Ef, ph_f, bas, lv, phv, ev, chs, ec, grad=True):
    """dsum Р-205 (с цепочкой − без в наборе Δ < ec) для петли phv при энергии ev; dE/dε; G = ∂E/∂φ"""
    Bv = B * phv
    E = dE = 0.0
    G = np.zeros(N)
    sq = np.sqrt(h)
    for lm in range(LMAX + 1):
        kh = [k for k in chs if tj2(lm, k, lv) > 0]
        if not kh:
            continue
        e, V, nocc = bas[lm]
        keep = (np.arange(len(e)) >= nocc) & (e < ec)
        em, Vm = e[keep], V[:, keep]
        holes = [c for c in core if c[1] == lm]
        om_p = ev - em
        need = set()
        for k in kh:
            for (a, ls) in chs[k]['pairs']:
                kd, ke, Cd, Cx = coef1(lv, a[1], lm, ls)
                for k2 in ke:
                    need.add((a, k2))
        CGa = {(a, k2): sq * (gk(k2) @ (Vm * (B * ph_f[a])[:, None])) for (a, k2) in need}
        for k in kh:
            ch = chs[k]
            al = (2 * lm + 1) * tj2(lm, k, lv)
            Um = sq * (gk(k) @ (Vm * Bv[:, None]))
            Uh = [h * (gk(k) @ (Bv * ph_f[c])) for c in holes]
            P = ch['P']
            F = np.zeros((P, len(em)))
            Ex = np.zeros((P, len(em)))
            Fh = np.zeros((P, len(holes)))
            Eh = np.zeros((P, len(holes)))
            Yvb = {}
            for i, (a, ls) in enumerate(ch['pairs']):
                sl = slice(ch['off'][i], ch['off'][i + 1])
                Vs = ch['Vc'][(a, ls)][1]
                w = ch['wv'][ch['off'][i]]
                F[sl] = np.sqrt(w) * (Vs.T @ (Um * (B * ph_f[a])[:, None]))
                kd, ke, Cd, Cx = coef1(lv, a[1], lm, ls)
                ii = kd.index(k)
                for j, k2 in enumerate(ke):
                    if abs(Cx[ii, j]) > 1e-12:
                        Ex[sl] += Cx[ii, j] / np.sqrt(w) * (Vs.T @ (CGa[(a, k2)] * Bv[:, None]))
                for ci, c in enumerate(holes):
                    Fh[sl, ci] = np.sqrt(w) * (Vs.T @ (B * Uh[ci] * ph_f[a]))
                    kd2, ke2, Cd2, Cx2 = coef2(lv, c[1], a[1], ls)
                    i2 = kd2.index(k)
                    for j, k2 in enumerate(ke2):
                        if abs(Cx2[i2, j]) > 1e-12:
                            if (a, k2) not in Yvb:
                                Yvb[(a, k2)] = h * (gk(k2) @ (Bv * ph_f[a]))
                            Eh[sl, ci] += Cx2[i2, j] / np.sqrt(w) * (Vs.T @ (B * ph_f[c] * Yvb[(a, k2)]))
            Om, dl, R = ch['Om'], ch['dlt'], ch['R']
            f, g = R.T @ F, R.T @ Ex
            iden = 1.0 / (om_p[None, :] - Om[:, None])
            idU = 1.0 / (om_p[None, :] - dl[:, None])
            iO = (1.0 / Om)[:, None]
            E += al * h * float(np.sum(f ** 2 * iO * iden)) - h * float(np.sum(f * g * iO * iden))
            E -= al * h * float(np.sum(F ** 2 * idU)) - h * float(np.sum(F * Ex * idU))
            dE -= al * h * float(np.sum(f ** 2 * iO * iden ** 2)) - h * float(np.sum(f * g * iO * iden ** 2))
            dE += al * h * float(np.sum(F ** 2 * idU ** 2)) - h * float(np.sum(F * Ex * idU ** 2))
            if holes:
                om_h = np.array([ev - Ef[c] for c in holes])
                fh, gh = R.T @ Fh, R.T @ Eh
                ib = 1.0 / (om_h[None, :] + Om[:, None])
                ibU = 1.0 / (om_h[None, :] + dl[:, None])
                E += h * float(np.sum((al * fh ** 2 - fh * gh) * iO * ib)) - h * float(np.sum((al * Fh ** 2 - Fh * Eh) * ibU))
                dE += -h * float(np.sum((al * fh ** 2 - fh * gh) * iO * ib ** 2)) + h * float(np.sum((al * Fh ** 2 - Fh * Eh) * ibU ** 2))
            if not grad:
                continue
            YF = R @ ((2 * al * h * f - h * g) * iO * iden) - (2 * al * h * F - h * Ex) * idU
            YE = R @ (-h * f * iO * iden) + h * F * idU
            T = np.zeros((N, len(em)))
            Zacc = {}
            for i, (a, ls) in enumerate(ch['pairs']):
                sl = slice(ch['off'][i], ch['off'][i + 1])
                Vs = ch['Vc'][(a, ls)][1]
                w = ch['wv'][ch['off'][i]]
                T += np.sqrt(w) * (B * ph_f[a])[:, None] * (Vs @ YF[sl])
                kd, ke, Cd, Cx = coef1(lv, a[1], lm, ls)
                ii = kd.index(k)
                Zs = None
                for j, k2 in enumerate(ke):
                    if abs(Cx[ii, j]) > 1e-12:
                        if Zs is None:
                            Zs = Vs @ YE[sl]
                        Zacc[(a, k2)] = Zacc.get((a, k2), 0.0) + Cx[ii, j] / np.sqrt(w) * Zs
            G += sq * B * np.einsum('xm,xm->x', Vm, gk(k) @ T)
            for (a, k2), Zv in Zacc.items():
                G += B * np.einsum('xm,xm->x', Zv, CGa[(a, k2)])
            if holes:
                YFh = R @ ((2 * al * h * fh - h * gh) * iO * ib) - (2 * al * h * Fh - h * Eh) * ibU
                YEh = R @ (-h * fh * iO * ib) + h * Fh * ibU
                tc = np.zeros((N, len(holes)))
                uacc = {}
                for i, (a, ls) in enumerate(ch['pairs']):
                    sl = slice(ch['off'][i], ch['off'][i + 1])
                    Vs = ch['Vc'][(a, ls)][1]
                    w = ch['wv'][ch['off'][i]]
                    tc += np.sqrt(w) * (B * ph_f[a])[:, None] * (Vs @ YFh[sl])
                    VY = Vs @ YEh[sl]
                    for ci, c in enumerate(holes):
                        kd2, ke2, Cd2, Cx2 = coef2(lv, c[1], a[1], ls)
                        i2 = kd2.index(k)
                        for j, k2 in enumerate(ke2):
                            if abs(Cx2[i2, j]) > 1e-12:
                                uacc[(a, k2)] = uacc.get((a, k2), 0.0) + Cx2[i2, j] / np.sqrt(w) * B * ph_f[c] * VY[:, ci]
                gt = gk(k) @ tc
                for ci, c in enumerate(holes):
                    G += h * B * ph_f[c] * gt[:, ci]
                for (a, k2), u in uacc.items():
                    G += h * B * ph_f[a] * (gk(k2) @ u)
    return E, dE, G


def sigma_form(core, Ef, ph_f, bas, lv, phv, ev, chs, grad=True, ecut=None, lmax=None, ec=None):
    """Σ Ш = З (набор ecut, ℓ ≤ lmax) + разность цепочки (Δ < ec); по умолчанию — наборы Р-203 и Р-205"""
    g = globals()
    g['ECUT'] = ECUT_FULL if ecut is None else ecut
    g['LMAX'] = LMAX_FULL if lmax is None else lmax
    try:
        Ez, dz, Gz = z_form(core, Ef, ph_f, bas, lv, phv, ev, grad)
        Ec, dc, Gc = c_form(core, Ef, ph_f, bas, lv, phv, ev, chs, EC if ec is None else ec, grad)
    finally:
        g['ECUT'], g['LMAX'] = ECUT_FULL, LMAX_FULL
    return Ez + Ec, dz + dc, Gz + Gc, (Ez, Ec)


def build_set(core, Ef, ph_f, bas, ec, kc, lmax):
    g = globals()
    g['LMAX'] = lmax
    try:
        return build(core, Ef, ph_f, bas, ec, kc)
    finally:
        g['LMAX'] = LMAX_FULL


FULL = (ECUT_FULL, LMAX_FULL, 100.0, 9)


def zero_part(core, Ef, ph_f, bas, chs0, states, third=False):
    """λ = 0: Σ_vv, ∂Σ/∂ε, ⟨w|Σ|v⟩ по всем местам канала; (в) и энергия места"""
    out = {}
    for st in states:
        nv, lv = st
        t0 = time.time()
        iv = nv - lv - 1
        e_all, V_all, nocc = bas[lv]
        ev, phv = e_all[iv], V_all[:, iv] / np.sqrt(h)
        Sv, dS, G, parts = sigma_form(core, Ef, ph_f, bas, lv, phv, ev, chs0, grad=True)
        cw = 0.5 * (V_all.T @ G) / np.sqrt(h)
        idx = np.arange(len(e_all))
        emp = (idx >= nocc) & (idx != iv)
        tb = -cw ** 2 / (e_all - np.where(emp, ev, ev - 1.0))
        o = dict(ev=ev, phv=phv, Sv=Sv, dS=dS, G=G, parts=parts, euler=0.5 * np.sum(phv * G) / Sv - 1, proj=cw[iv] / Sv - 1,
                 b=float(np.sum(tb[emp])), b1=float(np.sum(tb[emp & (e_all < 1)])), b100=float(np.sum(tb[emp & (e_all < 100)])),
                 en=Sv * dS, occ=cw[:nocc].copy())
        if third:
            co = np.where(emp, cw / (ev - e_all + np.where(emp, 0.0, 1.0)), 0.0)
            dv = V_all @ co / np.sqrt(h)
            Ed = sigma_form(core, Ef, ph_f, bas, lv, dv, ev, chs0, grad=False)[0]
            o['third'] = Ed - Sv * float(np.sum(co ** 2))
        o['t'] = time.time() - t0
        out[st] = o
    return out


def lam_part(Z, core, q, Ef, ph_f, bas, states, z0, sets, lam0=LAM0, ets=(ET,)):
    """первый порядок по α² (центральная разность): (а) — Σ_vv на перестроенной внутренней части и местах при закреплённых v и ε_v,
    по наборам sets; (б) = 2Σ_w ⟨w|h_ск + δF|v⟩⟨w|Σ|v⟩/(ε_v − ε_w) по всем w набора ниже ET (и занятым); (уровень) = ∂Σ/∂ε · ⟨v|h_ск + δF|v⟩"""
    Sa = {+1: {}, -1: {}}
    Fsub = {+1: {}, -1: {}}
    info = []
    Hs = Sb = None
    for sg in (+1, -1):
        t0 = time.time()
        sc = speed_core(Z, core, q, Ef, ph_f, bas, sg * lam0, ET)
        El, phl, basl = system_lam(Z, core, q, sc, sg * lam0)
        for lv in sorted(set(l for _, l in states)):
            Vs = sc['Sb'][lv][0]
            Fsub[sg][lv] = Vs.T @ fock_c(Z, lv, core, sc['ph'], q) @ Vs
        for si, (ecut, lmax, ec, kc) in enumerate(sets):
            chs_l = build_set(core, El, phl, basl, ec, kc, lmax)[0]
            for st in states:
                Sa[sg][(si, st)] = sigma_form(core, El, phl, basl, st[1], z0[st]['phv'], z0[st]['ev'], chs_l, grad=False,
                                              ecut=ecut, lmax=lmax, ec=ec)[0]
            del chs_l
        Hs, Sb = sc['Hs'], sc['Sb']
        info.append((sc['it'], sc['dE'], time.time() - t0))
    out = {}
    for st in states:
        nv, lv = st
        iv = nv - lv - 1
        Vs, nocc = Sb[lv]
        e_all = bas[lv][0]
        esub = e_all[(np.arange(len(e_all)) < nocc) | (e_all < ET)]
        dF = (Fsub[+1][lv] - Fsub[-1][lv]) / (2 * lam0)
        M = dF + Hs[lv]
        M = (M + M.T) / 2
        csub = 0.5 * (Vs.T @ z0[st]['G']) / np.sqrt(h)
        jj = np.arange(len(esub))
        b = {}
        for Et in ets:
            mk = (jj != iv) & ((jj < nocc) | (esub < Et))
            b[Et] = float(2 * np.sum(M[mk, iv] * csub[mk] / (esub[iv] - esub[mk])))
        out[st] = dict(a=[(Sa[+1][(si, st)] - Sa[-1][(si, st)]) / (2 * lam0) for si in range(len(sets))], b=b,
                       lev=z0[st]['dS'] * M[iv, iv], dFvv=dF[iv, iv], hvv=Hs[lv][iv, iv])
    return out, info


if MODE_W == 'proto':
    Z, cname = (11, 'Ne') if (ONLY_W is None or ONLY_W[0] == 'Na') else (55, 'Xe')
    core = cores[cname]
    t0 = time.time()
    q, Ef, ph_f, itf, cf, bas, ov = prepare(Z, core)
    print(f'ядро {time.time() - t0:.0f} с', flush=True)
    t0 = time.time()
    chs, info = build(core, Ef, ph_f, bas, EC, KC)
    print(f'цепочка {time.time() - t0:.0f} с', flush=True)
    nv, lv = outer[cname][0]
    ev = bas[lv][0][nv - lv - 1]
    phv = bas[lv][1][:, nv - lv - 1] / np.sqrt(h)
    t0 = time.time()
    _, _, o2 = second_order(core, Ef, ph_f, bas, nv, lv)
    t1 = time.time()
    _, _, oc, _, _ = valence(core, Ef, ph_f, bas, nv, lv, chs, EC)
    t2 = time.time()
    print(f'Р-203 {(o2["d"] + o2["x"] + o2["e2"]) * HC:.4f} ({t1 - t0:.0f} с), разность цепочки {dsum(oc) * HC:.4f} ({t2 - t1:.0f} с)', flush=True)
    t0 = time.time()
    Ez, dz, Gz = z_form(core, Ef, ph_f, bas, lv, phv, ev, True)
    t1 = time.time()
    Ec, dc, Gc = c_form(core, Ef, ph_f, bas, lv, phv, ev, chs, EC, True)
    t2 = time.time()
    print(f'форма: З {Ez * HC:.4f} ({t1 - t0:.0f} с), цепочка {Ec * HC:.4f} ({t2 - t1:.0f} с)', flush=True)
    print(f'  ½⟨v|G⟩/E − 1: З {0.5 * np.sum(phv * Gz) / Ez - 1:+.2e}, цепочка {0.5 * np.sum(phv * Gc) / Ec - 1:+.2e}', flush=True)
    # поляризация: ⟨w|Σ|v⟩ из G против [E(v + w) − E(v − w)] / 4 при закреплённой энергии
    e_all, V_all, nocc = bas[lv]
    for iw in (nv - lv, nv - lv + 3):
        phw = V_all[:, iw] / np.sqrt(h)
        sg = 0.5 * np.sum(phw * (Gz + Gc))
        Ep = sum(sigma_form(core, Ef, ph_f, bas, lv, phv + phw, ev, chs, grad=False)[3])
        Em = sum(sigma_form(core, Ef, ph_f, bas, lv, phv - phw, ev, chs, grad=False)[3])
        print(f'  место {iw} (ε {e_all[iw]:.3f}): из G {sg:+.6e}, из поляризации {(Ep - Em) / 4:+.6e}, расхождение {abs(sg / ((Ep - Em) / 4) - 1):.1e}', flush=True)
    # производная по энергии против конечной разности
    d1 = sigma_form(core, Ef, ph_f, bas, lv, phv, ev + 1e-4, chs, grad=False)[0]
    d0 = sigma_form(core, Ef, ph_f, bas, lv, phv, ev - 1e-4, chs, grad=False)[0]
    print(f'  ∂Σ/∂ε: {dz + dc:+.6e}, конечная разность {(d1 - d0) / 2e-4:+.6e}', flush=True)
    # (в) и энергия — для пробы
    Gt = Gz + Gc
    cw = 0.5 * (V_all.T @ Gt) / np.sqrt(h)
    idx = np.arange(len(e_all))
    emp = (idx >= nocc) & (idx != nv - lv - 1)
    Sv = Ez + Ec
    print(f'  Σ_vv {Sv * HC:.1f}; ⟨v|Σ|v⟩ из проекции {cw[nv - lv - 1] * HC:.1f}; (в) {-np.sum(cw[emp] ** 2 / (e_all[emp] - ev)) * HC:+.1f}, '
          f'из них места ниже 1: {-np.sum((cw ** 2 / (e_all - ev))[emp & (e_all < 1)]) * HC:+.1f}, ниже 100: {-np.sum((cw ** 2 / (e_all - ev))[emp & (e_all < 100)]) * HC:+.1f}; '
          f'энергия Σ·Σ\' {Sv * (dz + dc) * HC:+.1f}; занятые ⟨a|Σ|v⟩: {", ".join(f"{x * HC:+.1f}" for x in cw[:nocc])} см⁻¹', flush=True)


# ---------- проверки метода ----------
SET_R = (500.0, 5, 30.0, 6)      # меньший набор для (а): З ниже 500 ат. ед., ℓ ≤ 5; цепочка Δ < 30, k ≤ 6
if MODE_W in ('check', 'all'):
    print(f'сетка N = {N}; Σ: З — места ниже {ECUT_FULL:g} ат. ед., ℓ ≤ {LMAX_FULL}; цепочка — Δ < {EC:g}, k ≤ {KC}; перестройка — набор ниже {ET:g}, λ0 = {LAM0:g}')
    SETS = [FULL, SET_R]
    tests = {'Na': (11, 'Ne', [(4, 0), (4, 2)]), 'Cs': (55, 'Xe', [(7, 0), (6, 2), (5, 3)])}
    for sys_, (Z, cname, tv) in tests.items():
        if ONLY_W and sys_ not in ONLY_W:
            continue
        t0 = time.time()
        core = cores[cname]
        q, Ef, ph_f, itf, cf, bas, ov = prepare(Z, core)
        chs0, info0 = build(core, Ef, ph_f, bas, EC, KC)
        print(f'\n  {sys_}: ядро и цепочка {time.time() - t0:.0f} с', flush=True)
        z0 = zero_part(core, Ef, ph_f, bas, chs0, tv, third=True)
        for n_, st in enumerate(tv):
            nv, lv = st
            o = z0[st]
            _, _, o2 = second_order(core, Ef, ph_f, bas, nv, lv)
            _, _, oc, _, _ = valence(core, Ef, ph_f, bas, nv, lv, chs0, EC)
            extra = ''
            if n_ == 0:
                # ⟨w|Σ|v⟩ из G против поляризации [E(v + w) − E(v − w)] / 4; ∂Σ/∂ε против конечной разности
                e_all, V_all, nocc = bas[lv]
                phw = V_all[:, nv - lv + 2] / np.sqrt(h)
                sgv = 0.5 * np.sum(phw * o['G'])
                Ep = sigma_form(core, Ef, ph_f, bas, lv, o['phv'] + phw, o['ev'], chs0, grad=False)[0]
                Em = sigma_form(core, Ef, ph_f, bas, lv, o['phv'] - phw, o['ev'], chs0, grad=False)[0]
                d1 = sigma_form(core, Ef, ph_f, bas, lv, o['phv'], o['ev'] + 1e-4, chs0, grad=False)[0]
                d0 = sigma_form(core, Ef, ph_f, bas, lv, o['phv'], o['ev'] - 1e-4, chs0, grad=False)[0]
                extra = f'; ⟨w|Σ|v⟩ против поляризации {abs(sgv / ((Ep - Em) / 4) - 1):.1e}; ∂Σ/∂ε против разности {abs(o["dS"] / ((d1 - d0) / 2e-4) - 1):.1e}'
            print(f'   {nv}{letters[lv]}: З против Р-203 {abs(o["parts"][0] / (o2["d"] + o2["x"] + o2["e2"]) - 1):.1e}, цепочка против Р-205 {abs(o["parts"][1] / dsum(oc) - 1):.1e}; '
                  f'½⟨v|G⟩ против Σ_vv {abs(o["euler"]):.1e}{extra}', flush=True)
            print(f'      Σ_vv {o["Sv"] * HC:+.1f}; (в) {o["b"] * HC:+.2f} (места ниже 1: {o["b1"] * HC:+.2f}, ниже 100: {o["b100"] * HC:+.2f}); энергия места {o["en"] * HC:+.2f}; '
                  f'третий порядок (сведения) {o["third"] * HC:+.2f} см⁻¹; {o["t"]:.0f} с', flush=True)
        # λ = 0 в наборе перестройки — та же Σ (меньший набор, первое пробное место)
        if sys_ == 'Na':
            st = tv[0]
            sc0 = speed_core(Z, core, q, Ef, ph_f, bas, 0.0, ET)
            El0, phl0, basl0 = system_lam(Z, core, q, sc0, 0.0)
            ecut, lmax, ec, kc = SET_R
            S_a = sigma_form(core, El0, phl0, basl0, st[1], z0[st]['phv'], z0[st]['ev'], build_set(core, El0, phl0, basl0, ec, kc, lmax)[0],
                             grad=False, ecut=ecut, lmax=lmax, ec=ec)[0]
            S_b = sigma_form(core, Ef, ph_f, bas, st[1], z0[st]['phv'], z0[st]['ev'], build_set(core, Ef, ph_f, bas, ec, kc, lmax)[0],
                             grad=False, ecut=ecut, lmax=lmax, ec=ec)[0]
            print(f'   λ = 0 в наборе перестройки: Σ_vv {st[0]}{letters[st[1]]} против исходных мест {abs(S_a / S_b - 1):.1e}', flush=True)
        t1 = time.time()
        lp, linfo = lam_part(Z, core, q, Ef, ph_f, bas, tv, z0, SETS, ets=(1000.0, 2000.0, 5000.0))
        for st in tv:
            o = lp[st]
            print(f'   {st[0]}{letters[st[1]]}: (а) полный набор {o["a"][0] * HC:+.2f}, меньший {o["a"][1] * HC:+.2f} (отношение {o["a"][1] / o["a"][0]:.3f}); '
                  f'(б) при верхе 1000 / 2000 / 5000: {", ".join(f"{o["b"][Et] * HC:+.2f}" for Et in (1000.0, 2000.0, 5000.0))}; уровень {o["lev"] * HC:+.2f}; '
                  f'⟨v|δF|v⟩ {o["dFvv"] * HC:+.2f} (сдвиг Р-206), ⟨v|h_ск|v⟩ {o["hvv"] * HC:+.2f} см⁻¹', flush=True)
        print(f'   перестройка: итераций {linfo[0][0]}/{linfo[1][0]}, невязка {max(i[1] for i in linfo):.0e}; {time.time() - t1:.0f} с', flush=True)
        if sys_ == 'Cs':
            t1 = time.time()
            lp3, _ = lam_part(Z, core, q, Ef, ph_f, bas, tv, z0, [SET_R], lam0=3 * LAM0)
            print(f'   λ0 = {3 * LAM0:g} против {LAM0:g}, меньший набор: ' + ', '.join(f'{st[0]}{letters[st[1]]} (а) {lp3[st]["a"][0] / lp[st]["a"][1]:.4f}, (б) {lp3[st]["b"][ET] / lp[st]["b"][ET]:.4f}'
                                                                                for st in tv) + f'; {time.time() - t1:.0f} с', flush=True)
        print(f'  {sys_}: {time.time() - t0:.0f} с', flush=True)
        del chs0
    # La²⁺ — только отношения (5d и 4f входят в мерки)
    t0 = time.time()
    if ONLY_W and 'La2+' not in ONLY_W:
        sys.exit(0)
    core = cores['Xe']
    q, Ef, ph_f, itf, cf, bas, ov = prepare(57, core)
    chs0, info0 = build(core, Ef, ph_f, bas, EC, KC)
    tv = [(5, 2), (4, 3)]
    z0 = zero_part(core, Ef, ph_f, bas, chs0, tv)
    del chs0
    lp, linfo = lam_part(57, core, q, Ef, ph_f, bas, tv, z0, SETS, ets=(1000.0, 2000.0, 5000.0))
    for st in tv:
        o, p = z0[st], lp[st]
        print(f'  La2+ {st[0]}{letters[st[1]]}: (в) места ниже 1 / все {o["b1"] / o["b"]:.3f}, ниже 100 / все {o["b100"] / o["b"]:.3f}; '
              f'(а) меньший / полный набор {p["a"][1] / p["a"][0]:.3f}; (б) верх 1000 / 5000 {p["b"][1000.0] / p["b"][5000.0]:.4f}, 2000 / 5000 {p["b"][2000.0] / p["b"][5000.0]:.4f}; '
              f'½⟨v|G⟩ против Σ_vv {abs(o["euler"]):.1e}', flush=True)
    print(f'  La2+: {time.time() - t0:.0f} с')

# ---------- счёт ----------
MEAS2 = [('Ca+', '3d'), ('Sc2+', '3d'), ('Ti3+', '3d'), ('Sr+', '4d'), ('Y2+', '4d'), ('Zr3+', '4d'),
         ('Ba+', '5d'), ('La2+', '5d'), ('Ce3+', '5d'), ('La2+', '4f'), ('Ce3+', '4f')]
NONPEN = [('Sc2+', '4f'), ('Ti3+', '4f'), ('Y2+', '4f'), ('Zr3+', '4f'), ('Ba+', '4f')]
ROWS_S = {'K': ['Ca+', 'Sc2+', 'Ti3+'], 'Rb': ['Sr+', 'Y2+', 'Zr3+'], 'Cs': ['Ba+', 'La2+', 'Ce3+']}
EST = {'Na': 30, 'K': 130, 'Rb': 200, 'Cs': 250}       # оценка В-530 п. 6 (глубже, см⁻¹)
KEYS = ('С', 'Е')


def judge(R):
    """мерки по собранным системам: R[sys_] = dict(res={С: {место: см⁻¹}, Е: {...}}, adds={место: {часть: см⁻¹}}, chk=[...])"""
    rat = {kk: [] for kk in KEYS}
    r2 = {kk: {} for kk in KEYS}
    rp = {kk: [] for kk in KEYS}
    rnp = {kk: {} for kk in KEYS}
    other = {kk: [] for kk in KEYS}
    match = {kk: 0 for kk in KEYS}
    ncase, chk = 0, []
    for sys_, (Z, cname, lev, lim) in data.items():
        if sys_ not in R:
            continue
        chk += R[sys_]['chk']
        low_d = min(lev, key=lambda s: lev[s])
        for kk in KEYS:
            Eo = R[sys_]['res'][kk]
            low = min(Eo, key=lambda s: Eo[s])
            for s in lev:
                kq = int(s[0])
                dm = depth(Eo[s], kq, qch[sys_])
                ddat = depth(-lim + lev[s], kq, qch[sys_])
                if s[1] == 's':
                    rat[kk].append((sys_, ddat / dm - 1))
                elif s[1] == 'p':
                    rp[kk].append((sys_, ddat / dm - 1))
                elif (sys_, s) in MEAS2:
                    r2[kk][(sys_, s)] = ddat / dm
                elif (sys_, s) in NONPEN:
                    rnp[kk][(sys_, s)] = ddat / dm
                elif abs(dm) > 1000:
                    other[kk].append(f'{sys_} {s} {ddat / dm:.3f}')
            if sys_ != 'Na':
                match[kk] += (low == low_d)
        if sys_ != 'Na':
            ncase += 1
    print(f'\n  систем: {len(R)}; проверка: Σ_vv против E⁽²⁾ Ш — до {max(chk):.1f} см⁻¹ (Ш — с точностью 1 см⁻¹)')
    m1 = {}
    for kk in KEYS:
        v = np.array([x for _, x in rat[kk]])
        m1[kk] = np.mean(np.abs(v))
        print(f'  мерка 1 — {kk}: среднее (s − 1) {v.mean():+.4f}, среднее |s − 1| {m1[kk]:.4f}; наименьшее {1 + v.min():.3f} ({rat[kk][int(v.argmin())][0]}), '
              f'наибольшее {1 + v.max():.3f} ({rat[kk][int(v.argmax())][0]})')
    v = np.array([x for _, x in rat['Е']])
    verdict1 = 'закрывает s до 1 %' if (v.min() >= -0.01 and v.max() <= 0.01) else ('лучше' if m1['Е'] < m1['С'] else 'не лучше')
    print(f'  мерка 1 (Е): {verdict1}')
    sC, sE = dict(rat['С']), dict(rat['Е'])
    tow = [s_ for s_ in ('Rb', 'Cs') if s_ in sE and abs(sE[s_]) < abs(sC[s_])]
    print(f'  мерка 1б — s нейтральных Rb и Cs идёт к 1: {", ".join(f"{s_} {1 + sC[s_]:.3f} → {1 + sE[s_]:.3f}" for s_ in ("Rb", "Cs") if s_ in sE)} — '
          f'{"да" if len(tow) == 2 else "нет"}; Cs в пределах 1 % — {"да" if "Cs" in sE and abs(sE["Cs"]) <= 0.01 else "нет"}')
    m2 = {}
    for kk in KEYS:
        vals = r2[kk]
        m2[kk] = np.mean([abs(x - 1) for x in vals.values()])
        print(f'  мерка 2 — {kk}: среднее |d, f − 1| по {len(vals)} {m2[kk]:.4f}; ' + ', '.join(f'{a} {b} {x:.3f}' for (a, b), x in vals.items()))
    in3 = all(abs(x - 1) <= 0.03 for x in r2['Е'].values())
    print(f'  мерка 2 (Е): среднее {"не хуже" if m2["Е"] <= m2["С"] else "хуже"} С; все в ±3 % — {"да" if in3 else "нет"}')
    m3 = {}
    for kk in KEYS:
        v = np.array([x for _, x in rp[kk]])
        m3[kk] = np.mean(np.abs(v))
        print(f'  мерка 3 — p, {kk}: среднее |p − 1| {m3[kk]:.4f}; от {1 + v.min():.3f} до {1 + v.max():.3f}; ' + ', '.join(f'{a} {1 + x:.3f}' for a, x in rp[kk]))
    print(f'  мерка 3 (Е): {"лучше" if m3["Е"] < m3["С"] else "не лучше"}')
    rows_ok = []
    for nn, ions in ROWS_S.items():
        if nn in sE and all(i_ in sE for i_ in ions):
            dn = sC[nn] - sE[nn]
            di = [sC[i_] - sE[i_] for i_ in ions]
            rows_ok.append(dn > max(di))
            print(f'  мерка 4 — сдвиг отношения s (С − Е): {nn} {dn:+.4f}; ионы {", ".join(f"{i_} {d_:+.4f}" for i_, d_ in zip(ions, di))} — '
                  f'нейтральный больше: {"да" if dn > max(di) else "нет"}')
    print(f'  мерка 4: {sum(rows_ok)} ряда из {len(rows_ok)}')
    print(f'  мерка 5 — нижнее место против данных (из {ncase}): ' + ', '.join(f'{kk} {match[kk]}' for kk in KEYS))
    mnp = {kk: np.mean([abs(x - 1) for x in rnp[kk].values()]) for kk in KEYS}
    print(f'  мерка 6 — не заходящие 4f: ' + '; '.join(f'{kk} среднее |r − 1| {mnp[kk]:.4f} (' + ', '.join(f'{a} {x:.3f}' for (a, b), x in rnp[kk].items()) + ')'
                                                    for kk in KEYS) + f' — к 1: {"да" if mnp["Е"] < mnp["С"] else "нет"}')
    ad = {(s_, n_): v_ for s_ in R for n_, v_ in R[s_]['adds'].items()}
    print('  сведения — оценка В-530 п. 6 против счёта (s нейтральных, глубже на, см⁻¹): ' +
          ', '.join(f'{s_} {EST[s_]} → {-sum(ad[(s_, n_)].values()):.0f}' for s_, n_ in (('Na', '3s'), ('K', '4s'), ('Rb', '5s'), ('Cs', '6s')) if (s_, n_) in ad) +
          '; Cs 6s без перестройки петли вторым порядком ((а) + (б) + уровень): ' +
          (f'{-(ad[("Cs", "6s")]["а"] + ad[("Cs", "6s")]["б"] + ad[("Cs", "6s")]["уровень"]):.0f} (оценка 60)' if ('Cs', '6s') in ad else '—'))
    print('  сведения — прочие места (Е): ' + ', '.join(other['Е']))
    th = [(s_, n_, R[s_]['third'][n_], R[s_]['adds'][n_]['в']) for s_ in R for n_ in R[s_].get('third', {})]
    if th:
        big = sorted(th, key=lambda t: -abs(t[2]) / max(abs(t[3]), 1e-9))[:6]
        print('  сведения — третий порядок против (в), наибольшие доли: ' + ', '.join(f'{a} {b} {c:+.1f} / {d:+.1f}' for a, b, c, d in big))


if MODE_W in ('run', 'all'):
    import json
    SET_A = SET_R if len(ARGV) < 8 else (float(ARGV[4]), int(ARGV[5]), float(ARGV[6]), int(ARGV[7]))
    # Ш (Р-205) — из его вывода (коммит 738a9ff): энергии мест и E⁽²⁾ каждого места (Р-203 + разность цепочки), с точностью 1 см⁻¹
    prevS, e2S, cur = {}, {}, None
    for line in open(os.path.join(here, 'atom_screen2_output.txt'), encoding='utf-8').read().split('\n'):
        mm = re.match(r'^  (\S+): размер цепочки', line)
        if mm:
            cur = mm.group(1)
            e2S[cur] = {}
            continue
        mm = re.match(r'^    (\d[spdf]): E⁽²⁾ Р-203\s+(-?\d+) .*всего\s+([+-]?\d+) см', line)
        if mm and cur:
            e2S[cur][mm.group(1)] = int(mm.group(2)) + int(mm.group(3))
            continue
        mm = re.match(r'^    Ш\s*: нижнее (\S+); ионизация\s+(-?\d+) \(\s*-?\d+\); над нижним: (.*)$', line)
        if mm and cur:
            prevS[cur] = {s_: -int(mm.group(2)) + int(v_) for s_, v_ in re.findall(r'(\d[spdf])\s+(-?\d+) \(\s*-?\d+\)', mm.group(3))}
    # С (Р-206) = Ш + сдвиг — сдвиги из его вывода (коммит d530898), с точностью 0,1 см⁻¹
    shC, cur = {}, None
    for line in open(os.path.join(here, 'atom_speed_output.txt'), encoding='utf-8').read().split('\n'):
        mm = re.match(r'^  (\S+): α₁ ', line)
        if mm:
            cur = mm.group(1)
            shC[cur] = {}
            continue
        mm = re.match(r'^    (\d[spdf]): сдвиг\s+([+-][\d.]+) см', line)
        if mm and cur:
            shC[cur][mm.group(1)] = float(mm.group(2))
    tag = 'all' if not ONLY_W else '_'.join(ONLY_W).replace('+', 'p')
    print(f'\n=== Е — С (Р-206) + второй порядок на перестроенной системе (В-530): (в) петля со вторым порядком, энергия места, '
          f'(а) внутренняя часть и места с поправкой на скорость (набор: З ниже {SET_A[0]:g}, ℓ ≤ {SET_A[1]}, цепочка Δ < {SET_A[2]:g}, k ≤ {SET_A[3]}), '
          f'(б) петля с поправкой на скорость, уровень петли; λ0 = {LAM0:g}, верх перестройки {ET:g}; системы: {tag}')
    R = {}
    for sys_, (Z, cname, lev, lim) in data.items():
        if ONLY_W and sys_ not in ONLY_W:
            continue
        t0 = time.time()
        core = cores[cname]
        q, Ef, ph_f, itf, cf, bas, ov = prepare(Z, core)
        chs0, info0 = build(core, Ef, ph_f, bas, EC, KC)
        states = list(outer[cname])
        z0 = zero_part(core, Ef, ph_f, bas, chs0, states, third=True)
        del chs0
        lp, linfo = lam_part(Z, core, q, Ef, ph_f, bas, states, z0, [SET_A])
        res = {'С': {}, 'Е': {}}
        adds, chk, lines, third_ = {}, [], [], {}
        for st in states:
            nv, lv = st
            nm = f'{nv}{letters[lv]}'
            o, p = z0[st], lp[st]
            parts = dict(в=o['b'], энергия=o['en'], а=p['a'][0], б=p['b'][ET], уровень=p['lev'])
            tot = sum(parts.values())
            adds[nm] = {k_: float(v_ * HC) for k_, v_ in parts.items()}
            third_[nm] = float(o['third'] * HC)
            res['С'][nm] = prevS[sys_][nm] + shC[sys_][nm]
            res['Е'][nm] = res['С'][nm] + float(tot * HC)
            chk.append(float(abs(o['Sv'] * HC - e2S[sys_][nm])))
            lines.append(f'    {nm}: Σ_vv {o["Sv"] * HC:+8.1f} (Ш {e2S[sys_][nm]:+6d}); (в) {o["b"] * HC:+7.1f}, энергия места {o["en"] * HC:+6.1f}, (а) {p["a"][0] * HC:+7.1f}, '
                         f'(б) {p["b"][ET] * HC:+7.1f}, уровень {p["lev"] * HC:+6.1f}; всего {tot * HC:+8.1f} см⁻¹ (− глубже); третий порядок (сведения) {o["third"] * HC:+.1f}; ⟨v|δF|v⟩ {p["dFvv"] * HC:+.1f} (сдвиг Р-206 {shC[sys_][nm]:+.1f})')
        R[sys_] = dict(res=res, adds=adds, chk=chk, third=third_)
        low_d = min(lev, key=lambda s: lev[s])
        print(f'\n  {sys_}: нижнее по данным {low_d}, предел {lim:.0f}; перестройка: итераций {linfo[0][0]}/{linfo[1][0]}, невязка {max(i[1] for i in linfo):.0e}; '
              f'{time.time() - t0:.0f} с')
        for l in lines:
            print(l)
        for kk in KEYS:
            Eo = res[kk]
            low = min(Eo, key=lambda s: Eo[s])
            rel = ', '.join(f'{s} {Eo[s] - Eo[low]:8.0f} ({lev[s] - lev[low_d]:8.0f})' for s in lev)
            dl = []
            for s in lev:
                kq = int(s[0])
                dm = depth(Eo[s], kq, qch[sys_])
                ddat = depth(-lim + lev[s], kq, qch[sys_])
                dl.append(f'{s} {ddat / dm:.3f}' if abs(dm) > 1000 else f'{s} {ddat - dm:+.0f}см')
            print(f'    {kk}: нижнее {low}; ионизация {-Eo[low]:8.0f} ({lim:8.0f}); над нижним: {rel}')
            print(f'       глубина данные / модель: ' + ', '.join(dl))
        sys.stdout.flush()
        json.dump(R, open(os.path.join(here, f'atom_rebuild_part_{tag}.json'), 'w', encoding='utf-8'), ensure_ascii=False, indent=1)
    judge(R)

if MODE_W == 'sum':
    import json
    R = {}
    for fn in ONLY_W:
        R.update(json.load(open(os.path.join(here, fn), encoding='utf-8')))
    print(f'=== Е — мерки по частям счёта: {", ".join(ONLY_W)}')
    judge(R)
