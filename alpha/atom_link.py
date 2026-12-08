# Где в среде лежит связь электрона с протоном (правила: atom_link_rules_2026-12-08.md)
import numpy as np

def fib_sphere(N):
    i = np.arange(N) + 0.5
    z = 1 - 2*i/N
    phi = np.pi*(1 + 5**0.5)*i
    s = np.sqrt(1 - z*z)
    return np.stack([s*np.cos(phi), s*np.sin(phi), z], axis=1)

def layer(r, center, other, q_other, N):
    # перекрёстный член слоя радиуса r вокруг заряда +1 в center, второй заряд q_other в other:
    # S(r) = (1/4π)∮ E_c·E_o dA = (1/N) Σ r̂·E_o  (E_c = r̂/r²)
    u = fib_sphere(N)
    x = center + r*u
    d = x - other
    Eo = q_other*d/np.linalg.norm(d, axis=1)[:, None]**3
    return np.mean(np.sum(u*Eo, axis=1))

P = np.array([0., 0., 0.]); E = np.array([0., 0., 1.])

print('1. Слои вокруг протона (A = 1): S(r) и ожидание (0 внутри, −1/r² снаружи)')
for r in [0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 1.05, 1.2, 2, 5, 20]:
    S = layer(r, P, E, -1.0, 200000)
    th = 0.0 if r < 1 else -1/r**2
    print(f'   r = {r:5}: S = {S:+.6f}   ожидание {th:+.6f}')

def total(a, b, center, other, qo, n=60, N=100000, log=False):
    x, w = np.polynomial.legendre.leggauss(n)
    if log:
        la, lb = np.log(a), np.log(b)
        t = 0.5*(lb - la)*x + 0.5*(lb + la); rs = np.exp(t); ws = 0.5*(lb - la)*w*rs
    else:
        rs = 0.5*(b - a)*x + 0.5*(b + a); ws = 0.5*(b - a)*w
    return sum(wi*layer(ri, center, other, qo, N) for ri, wi in zip(rs, ws))

ins = total(1e-4, 0.99, P, E, -1.0)
out = total(1.01, 200, P, E, -1.0, log=True)
print(f'   сумма внутри (r от 0 до 0,99): {ins:+.6f};  полоска 0,99–1,01 по Ф1: внутри 0, снаружи {-(1-1/1.01):+.6f}')
print(f'   сумма снаружи (1,01–200): {out:+.6f};  хвост за 200 по Ф1: {-1/200:+.6f}')
print(f'   снаружи всего: {out - (1-1/1.01) - 1/200:+.6f} (ожидание −1)')
print()
print('2. Слои вокруг электрона (заряд −1 в центре, протон +1 на расстоянии 1)')
ins_e = total(1e-4, 0.99, E, P, +1.0)   # знак: (−1)·(+1) — перекрёстный член с минусом
print(f'   сумма внутри шара вокруг электрона: {-ins_e:+.6f} (ожидание 0)')
print()

def dot(x, z):
    r1 = np.sqrt(x*x + z*z); r2 = np.sqrt(x*x + (z - 1)**2)
    return -(x*x + z*(z - 1))/(r1**3*r2**3)

def diam_ball(n):
    g, w = np.polynomial.legendre.leggauss(n)
    s = 0.25*(g + 1); ws = 0.25*w
    th = 0.5*np.pi*(g + 1); wt = 0.5*np.pi*w
    S, T = np.meshgrid(s, th, indexing='ij')
    x = S*np.sin(T); z = 0.5 + S*np.cos(T)
    f = 0.5*S*S*np.sin(T)*dot(x, z)
    return np.sum(f*ws[:, None]*wt[None, :])

def lens(n):
    g, w = np.polynomial.legendre.leggauss(n)
    z = 0.5*(g + 1); wz = 0.5*w
    u = 0.5*(g + 1); wu = 0.5*w
    Z, U = np.meshgrid(z, u, indexing='ij')
    rm2 = 1 - np.maximum(Z, 1 - Z)**2
    x = U*np.sqrt(rm2)
    f = 0.5*U*rm2*dot(x, Z)
    return np.sum(f*wz[:, None]*wu[None, :])

print('3. Узкое «между» (шар на отрезке p–e как на диаметре) и линза (пересечение двух шаров радиуса A)')
for n in (200, 800, 3200):
    print(f'   сетка {n}: шар на диаметре {diam_ball(n):+.5f}   линза {lens(n):+.5f}')
print()
al = 1/137.035999; mp = 938.27208816; u_MeV = 931.49410242
mH, mpu, meu = 1.007825031898, 1.007276466621, 0.000548579909065
print('4. Собственное поле протона внутри атома и масса атома')
print(f'   (α/2)·m_p·c² = {al/2*mp:.4f} МэВ (поле протона от радиуса его обхода до a₀; e²/2a₀ = 13,6 эВ — пренебрежимо)')
print(f'   данные: m_p + m_e − m(¹H) = {(mpu + meu - mH)*u_MeV*1e6:.1f} эВ (неопределённость m(¹H) ~13 эВ; другой источник даёт на ~0,3 кэВ иначе)')
