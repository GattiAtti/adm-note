# Exact checks of the Maxwell part of chapter 1: Lagrangian, momenta, Hamiltonian, Hamilton's equations, Gauss law, gauge transformations, and the formulas behind its four figures.
from sympy import *
bad = []
def ok(s, b): print(('PASS ' if b else 'FAIL ') + s, flush=True); bad.append(s) if not b else None
zero = lambda e: all(simplify(expand(w.doit())) == 0 for w in (e if isinstance(e, MatrixBase) else Matrix([e])))
X = t, x, y, z = symbols('t x y z', real=True); S = X[1:]; F_ = lambda s: Function(s, real=True)(*X); eta = diag(-1, 1, 1, 1)
grad = lambda f: Matrix([f.diff(c) for c in S]); div = lambda v: sum(v[i].diff(S[i]) for i in range(3)); curl = lambda v: Matrix([v[(i + 2) % 3].diff(S[(i + 1) % 3]) - v[(i + 1) % 3].diff(S[(i + 2) % 3]) for i in range(3)])
var = lambda L, q: L.diff(q) - sum(L.diff(q.diff(c)).diff(c) for c in S)                       # variation of int d^3x L with respect to q, first derivatives only

# 1. fields and Lagrangian for arbitrary potentials A_alpha(t, x); F_{0a} = -E_a, F_{ab} = eps_{abc} B_c
A0, A = F_('A0'), Matrix([F_(f'A{i}') for i in (1, 2, 3)]); AA = [A0, *A]; F = Matrix(4, 4, lambda m, n: AA[n].diff(X[m]) - AA[m].diff(X[n])); FU = eta*F*eta
E, B = grad(A0) - A.diff(t), curl(A); L = -sum(F[m, n]*FU[m, n] for m in range(4) for n in range(4))/4
ok('F_0a = -E_a, F_ab = eps_abc B_c', zero(Matrix([F[0, i + 1] + E[i] for i in range(3)])) and zero(Matrix([F[i + 1, j + 1] - sum(LeviCivita(i, j, k)*B[k] for k in range(3)) for i in range(3) for j in range(3)])))
ok('L = (E^2 - B^2)/2', zero(L - (E.dot(E) - B.dot(B))/2)); Ld = expand(L)
ok('momentum of A_a is -E^a, momentum of A_0 is 0', zero(Matrix([Ld.diff(A[i].diff(t)) + E[i] for i in range(3)])) and Ld.diff(A0.diff(t)) == 0)
ok('control: the momentum is not +E^a', not zero(Matrix([Ld.diff(A[i].diff(t)) - E[i] for i in range(3)])))

# 2. Legendre transform and Hamilton's equations, with a charge density rho and a current j as given sources
P = Matrix([F_(f'P{i}') for i in (1, 2, 3)]); Ad = P + grad(A0); LP = (P.dot(P) - B.dot(B))/2; H = (P.dot(P) + B.dot(B))/2 - A0*div(P)
ok('P.A_dot - L = H + total derivative', zero(P.dot(Ad) - LP - H - div(A0*P)))
ok('A_dot = dH/dP = P + grad A_0', zero(Matrix([var(H, q) for q in P]) - Ad)); ok('P_dot = -dH/dA = -curl B', zero(Matrix([var(H, q) for q in A]) - curl(B)))
ok('dH/dA_0 = -div P = div E', zero(var(H, A0) + div(P)))
d4 = lambda n: sum(FU[m, n].diff(X[m]) for m in range(4))
ok('d_a F^{ab}: b = 0 is -div E, b = c is curl B - dE/dt up to sign', zero(d4(0) + div(E)) and zero(Matrix([d4(i + 1) for i in range(3)]) - (E.diff(t) - curl(B))))
rho, J = F_('rho'), Matrix([F_(f'j{i}') for i in (1, 2, 3)]); HJ = H - A0*rho - A.dot(J)
ok('with sources: div E = rho and dE/dt = curl B - j', zero(var(HJ, A0) - (div(-P) - rho)) and zero(Matrix([var(HJ, q) for q in A]) - (curl(B) - J)))
ok('Faraday: dB/dt = -curl E, and div B = 0, are identities', zero(B.diff(t) + curl(E)) and zero(div(B))); ok('Gauss law is kept: div curl B = 0', zero(div(curl(B))))

# 3. the Gauss law generates gauge transformations: {f, g} = int (df/dA dg/dP - df/dP dg/dA), E = -P
Psi = F_('Psi'); G = -Psi*div(P); dA, dP = Matrix([var(G, q) for q in P]), -Matrix([var(G, q) for q in A])
ok('{A_a, G[Psi]} = d_a Psi, {E^a, G[Psi]} = 0', zero(dA - grad(Psi)) and zero(dP)); ok('{G[Psi], int (P^2 + B^2)/2} = 0: up to a divergence', zero(curl(B).dot(grad(Psi)) - div(Psi*curl(B))))
new = lambda e: e.subs({A0: A0 + Psi.diff(t), **{A[i]: A[i] + Psi.diff(S[i]) for i in range(3)}}, simultaneous=True).doit()
ok('E and B do not change', zero(Matrix([new(q) for q in E]) - E) and zero(Matrix([new(q) for q in B]) - B))
T00 = sum(F[0, m]*F[0, n]*eta[m, n] for m in range(4) for n in range(4)) + sum(F[m, n]*FU[m, n] for m in range(4) for n in range(4))/4
ok('T_00 = (E^2 + B^2)/2', zero(T00 - (E.dot(E) + B.dot(B))/2))

# 4. figure emwave: A = a(t, x) e_z, a = (1+s)/2 f(x-t) + (1-s)/2 f(x+t), A_0 = 0
s, w, a0 = symbols('s w a0', positive=True); f = lambda u: a0*exp(-u**2/w**2); a = (1 + s)/2*f(x - t) + (1 - s)/2*f(x + t); W = Matrix([0, 0, a]); e, b = -W.diff(t), curl(W)
ok('wave: equations, Gauss law, data A = f, P = -s f\'', zero(e.diff(t) - curl(b)) and zero(div(e)) and zero(a.subs(t, 0) - f(x)) and zero(a.diff(t).subs(t, 0) + s*f(x).diff(x)))
I = integrate(expand(f(x).diff(x)**2), (x, -oo, oo)); d0 = lambda q: simplify(expand(q.subs(t, 0).doit()))
en, mo = (e.dot(e) + b.dot(b))/2, e.cross(b)[0]
ok('wave: energy (1+s^2)/2 I, momentum s I, I = a0^2 sqrt(pi/2)/w', zero(I - a0**2*sqrt(pi/2)/w) and zero(d0(en) - (1 + s**2)/2*f(x).diff(x)**2) and zero(d0(mo) - s*f(x).diff(x)**2))
ok('wave: both are conserved', zero(en.diff(t) + mo.diff(x)) and zero(mo.diff(t) + en.diff(x)))

# 5. figure gauss: flux of a charge q on the axis through the part of the sphere (centre c, radius R) between the angles 0 and th is q/2 (cos b(0) - cos b(th))
th, q, R, d = symbols('th q R d', positive=True); u = symbols('u', real=True)                    # d: distance from the charge to the centre, u = cos th
r = sqrt(R**2 + d**2 + 2*R*d*u); flux = q/(4*pi)*(R + d*u)/r**3*2*pi*R**2; cb = (d + R*u)/r       # E.n dA, with r_vec.n = R + d cos th and dA = 2 pi R^2 du
ok('flux through a cap', simplify(flux + (q/2*(-cb)).diff(u)) == 0); tot = lambda dd: simplify(q/2*(cb.subs(u, 1) - cb.subs(u, -1)).subs(d, dd))
ok('total flux: q inside, 0 outside', all(tot(R*k) == q for k in (0, Rational(1, 3), Rational(9, 10))) and all(tot(R*k) == 0 for k in (Rational(11, 10), 2, 7)))

# 6. figure freepot: flux tube B = b exp(-r^2/w^2) e_z, E = 0, with A_0 = c psi and A(t) = A(0) + t c grad psi
rr, c, p = symbols('rr c p', positive=True); r2 = x**2 + y**2; g = b0 = symbols('b0', positive=True); k = b0*w**2/2*(1 - exp(-r2/w**2))/r2; At = Matrix([-y*k, x*k, 0]); ps = exp(-((x - p)**2 + (y - p)**2)/w); Q = At + t*c*Matrix([ps.diff(x), ps.diff(y), 0])
ok('flux tube: curl A = B at every t, and E = 0', zero(curl(Q) - Matrix([0, 0, b0*exp(-r2/w**2)])) and zero(Matrix([c*ps.diff(x), c*ps.diff(y), 0]) - Q.diff(t)))
ok('loop integral = pi w^2 b (1 - exp(-r^2/w^2)) = flux', zero(2*pi*rr*(rr*k.subs(y, 0).subs(x, rr)) - pi*w**2*b0*(1 - exp(-rr**2/w**2))) and zero(integrate(2*pi*rr*b0*exp(-rr**2/w**2), rr) + pi*w**2*b0*exp(-rr**2/w**2)))

# 7. figure modes: one wave, A = a cos(k.x), P = p cos(k.x), gauge function lam sin(k.x)
kk, aa, pp = (Matrix(symbols(f'{n}1:4', real=True)) for n in 'kap'); lam = symbols('lam', real=True); ph = kk.dot(Matrix(S))
ok('one wave: div P ~ k.p, gauge moves a along k, B ~ k x a', zero(div(pp*cos(ph)) + kk.dot(pp)*sin(ph)) and zero(grad(lam*sin(ph)) - lam*kk*cos(ph)) and zero(curl(aa*cos(ph)) + kk.cross(aa)*sin(ph)) and zero(kk.cross(aa + lam*kk) - kk.cross(aa)))
raise SystemExit(1 if bad else 0)
