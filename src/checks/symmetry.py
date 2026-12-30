# Exact checks: which symmetry the simulated sheets have, that the evolution keeps it, and what the drawings of the sheets show.
from sympy import *
t, p, q, ph = symbols('t rho theta phi', real=True); rp = symbols('r_p', positive=True); bad = []
def zero(e): return all(simplify(together(expand(w.doit()))) == 0 for w in (e if isinstance(e, MatrixBase) else Matrix([e])))
def ok(s, b): print(('PASS ' if b else 'FAIL ') + s, flush=True); bad.append(s) if not b else None
def lie(xi, g, x): n = len(x); return Matrix(n, n, lambda a, b: sum(xi[c]*g[a, b].diff(x[c]) + g[c, b]*xi[c].diff(x[a]) + g[a, c]*xi[c].diff(x[b]) for c in range(n)))
def adm(N, U, h): L = h*U; n = len(U); return Matrix(n + 1, n + 1, lambda i, j: h[i - 1, j - 1] if i and j else (L[max(i, j) - 1] if i or j else -N**2 + (U.T*L)[0]))

# symmetric h_ab, N, N^a on every sheet = symmetry of space-time, for an arbitrary field xi in the sheets that does not depend on t
x = (t, p, ph); F = lambda s: Function(s, real=True)(*x); N, U, h = F('N'), Matrix([F('U1'), F('U2')]), Matrix([[F('h1'), F('h2')], [F('h2'), F('h3')]]); xi = [Integer(0), Function('x1')(p, ph), Function('x2')(p, ph)]; y = x[1:]
dN = sum(xi[c]*N.diff(x[c]) for c in (1, 2)); dU = Matrix([sum(xi[c]*U[a].diff(x[c]) - U[c - 1]*xi[a + 1].diff(x[c]) for c in (1, 2)) for a in (0, 1)]); dh = lie(xi[1:], h, y); L = h*U
want = zeros(3); want[1:, 1:] = dh; want[1:, 0] = dh*U + h*dU; want[0, 1:] = want[1:, 0].T; want[0, 0] = -2*N*dN + (2*dU.T*L + U.T*dh*U)[0]
ok('L_xi g is built from L_xi N, L_xi N^a and L_xi h_ab alone, so it vanishes when they do', zero(lie(xi, adm(N, U, h), x) - want))
ok('d_t commutes with L_xi: L_xi h_ab = 0 for all t gives L_xi (d_t h_ab) = 0', zero(lie(xi[1:], h.diff(t), y) - dh.diff(t)))
control = lie([Integer(0), Integer(0), t], adm(N, U, h), x); ok('control: a field xi that depends on t adds a term', not zero(control - t*adm(N, U, h).diff(ph)))
f = Matrix([[1, 0], [0, -1]]); ok('reflection phi -> -phi changes the sign of h_rho phi, so a symmetric sheet has none', zero(f.T*h*f - Matrix([[h[0, 0], -h[0, 1]], [-h[0, 1], h[1, 1]]])))

# wormhole: surface of revolution
A, r = Function('A', positive=True)(p), Function('r', positive=True)(p); dz = sqrt(A - r.diff(p)**2); z = Function('z')(p); X = Matrix([r*cos(ph), r*sin(ph), z]); J = X.jacobian((p, ph)); ind = (J.T*J).subs(z.diff(p), dz)
ok('surface of revolution with radius sqrt(B), dz^2 = A drho^2 - (d sqrt B)^2 has the metric A drho^2 + B dphi^2', zero(ind - diag(A, r**2)))
a, b = cos(t), rp*cosh(p)*cos(t); ok('wormhole: A - (d_rho sqrt B)^2 = cos^2 t (1 - r_+^2 sinh^2 rho): the same part of every sheet fits, and it shrinks by cos t', zero(a**2 - b.diff(p)**2 - cos(t)**2*(1 - rp**2*sinh(p)**2)))
ok('wormhole: Rbar = -2/cos^2 t on the sheet t, the same at every point', zero(-2/(a*b)*(b.diff(p)/a).diff(p) + 2/cos(t)**2))
B0 = Function('B0', positive=True)(p, ph); ok('control: without the symmetry the same drawing misses a term', not zero(((Matrix([sqrt(B0)*cos(ph), sqrt(B0)*sin(ph), 0]).diff(ph).T*Matrix([sqrt(B0)*cos(ph), sqrt(B0)*sin(ph), 0]).diff(ph))[0] - B0)))

# shell: spherical symmetry, equatorial section
R = symbols('R', positive=True); N, v = Function('N', positive=True)(t, R), Function('v', real=True)(t, R); x = (t, R, q, ph); g = adm(N, Matrix([N*v, 0, 0]), diag(1, R**2, R**2*sin(q)**2)); gi = g.inv()
rot = ([0, 0, 0, 1], [0, 0, sin(ph), cos(ph)*cot(q)], [0, 0, cos(ph), -sin(ph)*cot(q)]); ok('shell: the three rotations are symmetries of ds^2 for every N(t, R), v(t, R)', all(zero(lie([sympify(c) for c in k], g, x)) for k in rot))
G = lambda c, i, j: sum(gi[c, d]*(g[d, i].diff(x[j]) + g[d, j].diff(x[i]) - g[i, j].diff(x[d])) for d in range(4))/2
ok('shell: Gamma^theta_ab = 0 at theta = pi/2 for a, b = t, R, phi, so geodesics that start in the equatorial section stay in it', all(simplify(G(2, i, j).subs(q, pi/2)) == 0 for i in (0, 1, 3) for j in (0, 1, 3)))
ok('control: at another theta they leave it', simplify(G(2, 3, 3).subs(q, pi/4)) != 0)
ok('shell: the equatorial part of a sheet is dR^2 + R^2 dphi^2, a flat plane', zero(g.extract([1, 3], [1, 3]).subs(q, pi/2) - diag(1, R**2)))
ok('shell: g^RR = 1 - v^2 = 1 - 2m/R for every slicing function N, so flat sheets need m >= 0', zero(gi[1, 1] - (1 - v**2)))
print('ALL HOLD' if not bad else f'{len(bad)} FAILED'); raise SystemExit(bool(bad))
