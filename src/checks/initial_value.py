# Exact checks of the initial value problem in chapter 1: the sheet t = const, the dependence on the data, and the magnetic field that is let go (figure burst).
from sympy import *
bad = []
def ok(s, b): print(('PASS ' if b else 'FAIL ') + s, flush=True); bad.append(s) if not b else None
zero = lambda e: all(expand(w.doit()) == 0 for w in (e if isinstance(e, MatrixBase) else Matrix([e])))
X = t, x, y, z = symbols('t x y z', real=True); S = X[1:]; eta = diag(-1, 1, 1, 1)
div = lambda v: sum(v[i].diff(S[i]) for i in range(3)); curl = lambda v: Matrix([v[(i + 2) % 3].diff(S[(i + 1) % 3]) - v[(i + 1) % 3].diff(S[(i + 2) % 3]) for i in range(3)])

# 1. the sheet
J = Matrix([Symbol('t0'), *S]).jacobian(S); ok('metric on t = const is delta_ab, and the normal (1,0,0,0) is orthogonal and constant', J.T*eta*J == eye(3) and zero(J.T*eta*Matrix([1, 0, 0, 0])))
a, W = symbols('a W', positive=True); f = a*exp(-(x**2 + y**2)/W); hs = lambda q: hessian(f, (x, y)).subs({x: 0, y: 0}); N4 = 1                 # on top of the hill the gradient vanishes and N = 1
ok('bent sheet T = a exp(-r^2/W) in 2+1: curvature -2 det(dd f) = -8 a^2/W^2 on top', zero(-2*N4*hs(0).det() + 8*a**2/W**2)); ok('it is spacelike for a <= 0.45, W = 1.3', bool(2*Rational(45, 100)**2/(E*Rational(13, 10)) < 1))

# 2. the energy cannot run faster than light
Ev, Bv = Matrix(symbols('e1:4', real=True)), Matrix(symbols('b1:4', real=True)); P = Ev.cross(Bv); u = (Ev.dot(Ev) + Bv.dot(Bv))/2
ok('u^2 - S_a S^a = (E^2 - B^2)^2/4 + (E.B)^2 >= 0', zero(u**2 - P.dot(P) - (Ev.dot(Ev) - Bv.dot(Bv))**2/4 - Ev.dot(Bv)**2))
Ef, Bf = (Matrix([Function(f'{n}{i}')(*X) for i in range(3)]) for n in 'EB'); uf = (Ef.dot(Ef) + Bf.dot(Bf))/2
ok('du/dt + d_a S^a = 0 by the evolution equations', zero(Ef.dot(curl(Bf)) - Bf.dot(curl(Ef)) + div(Ef.cross(Bf))))

# 3. spherical means, for every plane wave exp(i k.y), k along the axis; c = cos of the angle to k
k, s = symbols('k s', positive=True); c, e0, c0 = symbols('c e0 c0', real=True); M = integrate(cos(k*s*c), (c, -1, 1))/2; w = expand((s*M).diff(s)*e0 + s*M*c0)
ok('d_t(t M_t[E_0]) + t M_t[curl B_0]: wave equation and data', zero(simplify(w.diff(s, 2) + k**2*w)) and limit(w, s, 0) == e0 and limit(w.diff(s), s, 0) == c0)
ok('Ampere twice: E_tt = curl(dB/dt) = -curl curl E = Laplace E when d_a E^a = 0', zero(curl(curl(Ef)) - Matrix([div(Ef).diff(q) for q in S]) + Matrix([sum(e.diff(q, 2) for q in S) for e in Ef])))

# 4. A = F(t, r^2) (-y, x, 0).  With a = r F the equation A_tt = -curl curl A is a_tt = a'' + 2a'/r - 2a/r^2
R2 = x**2 + y**2 + z**2; V = Matrix([-y, x, 0])
# exact test with the monomials F = q^n, n = 0..6, which are enough for a second-order operator with these coefficients
ok('curl curl (F V) = -(4 q F_qq + 10 F_q) V with q = r^2', all(zero(curl(curl(R2**n*V)) + (4*R2*n*(n - 1)*R2**max(n - 2, 0) + 10*n*R2**max(n - 1, 0))*V) for n in range(7)))
r = symbols('r', positive=True); A = Function('A')(r); Fr = A/r; dq = lambda e: e.diff(r)/(2*r); ok('the same in terms of a = r F', zero(r*(4*r**2*dq(dq(Fr)) + 10*dq(Fr)) - (A.diff(r, 2) + 2*A.diff(r)/r - 2*A/r**2)))
ok('d_a A^a = 0', all(zero(div(R2**n*V)) for n in range(7)))
ok('y_a B^a = 2 y^3 F', all(zero(Matrix(S).dot(curl(R2**n*V)) - 2*z*R2**n) for n in range(7))); ok('B^3 = (r a)\'/r on the plane y^3 = 0', all(zero(curl(R2**n*V)[2].subs({z: 0, y: 0, x: r}) - (r*r**(2*n + 1)).diff(r)/r) for n in range(7)))

# 5. the two basic solutions, a = u/r^2 - u'/r with u odd in r and u'' = u_tt
w = symbols('w', positive=True); U = lambda v: w**2/2*v*exp(-v**2/w**2); Q = lambda v: -w**3/4*exp(-v**2/w**2); amp = lambda u: u/r**2 - u.diff(r)/r; g = r*exp(-r**2/w**2)
a1, a2 = amp((U(r + t) + U(r - t))/2), amp((Q(r + t) - Q(r - t))/2); eq = lambda a: a.diff(r, 2) + 2*a.diff(r)/r - 2*a/r**2 - a.diff(t, 2)
ok('both solve the radial equation', zero(eq(a1)) and zero(eq(a2)))
ok('data: (g, 0) and (0, g/w)', zero(a1.subs(t, 0) - g) and zero(a1.diff(t).subs(t, 0)) and zero(a2.subs(t, 0)) and zero(a2.diff(t).subs(t, 0) - g/w))
c = symbols('c', real=True); ok('angular integrals: 8 pi/3 for sin^2, 4 pi/3 for cos^2', 2*pi*integrate(1 - c**2, (c, -1, 1)) == 8*pi/3 and 2*pi*integrate(c**2, (c, -1, 1)) == 4*pi/3)
WB = integrate(expand(8*pi/3*g**2 + 4*pi/3*(r*g).diff(r)**2), (r, 0, oo)); WE = integrate(4*pi/3*r**2*(g/w)**2, (r, 0, oo)); print('     energy of the data: magnetic', factor(simplify(WB)), '= %.4f at w = 0.6,' % WB.subs(w, Rational(3, 5)), 'electric', factor(simplify(WE)), '= %.4f' % WE.subs(w, Rational(3, 5)))
s = symbols('s', real=True); Um = w**2/2*s*exp(-s**2/w**2); cen = 2*(1 - 4*s**2/w**2 + Rational(4, 3)*s**4/w**4)*exp(-s**2/w**2)   # a = -u'''(0) r/3 + ... for odd u, and B^3 = 2 a/r in the centre
ok('field in the centre', zero(-2*Um.diff(s, 3)/3 - cen)); ok('it is below 1 % of 2 for t >= 3 w', bool((cen/2).subs(s, 3*w) < Rational(1, 100)) and all(k < 9 for k in Poly((1 - 4*symbols('v') + Rational(4, 3)*symbols('v')**2).diff(symbols('v')) - (1 - 4*symbols('v') + Rational(4, 3)*symbols('v')**2), symbols('v')).nroots()))
ok('largest value of g is w/sqrt(2e), at r = w/sqrt 2', zero(g.diff(r).subs(r, w/sqrt(2))) and zero(g.subs(r, w/sqrt(2)) - w/sqrt(2*E)))
raise SystemExit(1 if bad else 0)
