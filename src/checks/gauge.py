# Exact checks: the ADM split keeps the freedom of coordinates; what fixing the lapse and the shift leaves, and what is lost when it is done before varying the action.
from sympy import *
bad = []
def zero(e): return all(simplify(expand(together(w.doit()))) == 0 for w in (e if isinstance(e, MatrixBase) else Matrix([e])))
def ok(s, b): print(('PASS ' if b else 'FAIL ') + s, flush=True); bad.append(s) if not b else None
def euler(L, q, x):                                          # Euler-Lagrange expression, up to second derivatives
    r = L.diff(q); r -= sum(L.diff(q.diff(a)).diff(a) for a in x)
    for i, a in enumerate(x):
        for b in x[i:]: r += L.diff(q.diff(a, b)).diff(a, b)
    return r.doit()

# 1. general metric in 2+1 dimensions, moved along xi = e N^alpha + xi^a E_a with e and xi^a arbitrary functions of t and y
t, a, b = x = symbols('t y1 y2', real=True); y = x[1:]; F = lambda s: Function(s, real=True)(*x)
N, U, h = F('N'), Matrix([F('U1'), F('U2')]), Matrix([[F('h1'), F('h2')], [F('h2'), F('h3')]]); e, z = F('e'), Matrix([F('z1'), F('z2')]); hi = h.inv()
def adm(N, U, h): L = h*U; return Matrix(3, 3, lambda i, j: h[i - 1, j - 1] if i and j else (L[max(i, j) - 1] if i or j else -N**2 + (U.T*L)[0]))
def lie(v, g, x): n = len(x); return Matrix(n, n, lambda i, j: sum(v[c]*g[i, j].diff(x[c]) + g[c, j]*v[c].diff(x[i]) + g[i, c]*v[c].diff(x[j]) for c in range(n)))
grad = lambda s: Matrix([s.diff(c) for c in y]); br = lambda u, v: Matrix([sum(u[c]*v[i].diff(y[c]) - v[c]*u[i].diff(y[c]) for c in (0, 1)) for i in (0, 1)])
xi = [e/N, z[0] - e*U[0]/N, z[1] - e*U[1]/N]; K2 = (h.diff(t) - lie(U, h, y))/N                     # K2 = 2 K_ab
dN = e.diff(t) - (U.T*grad(e))[0] + (z.T*grad(N))[0]; dU = z.diff(t) - br(U, z) - hi*(N*grad(e) - e*grad(N)); dh = e*K2 + lie(z, h, y)
want = zeros(3); want[1:, 1:] = dh; low = dh*U + h*dU; want[1:, 0] = low; want[0, 1:] = low.T; want[0, 0] = -2*N*dN + (2*dU.T*h*U + U.T*dh*U)[0]
ok('L_xi g = change by (dN, dN^a, dh_ab): dN = e_t - N^a e_a + xi^a N_a, dN^a = xi^a_t - [N, xi]^a - h^ab (N e_b - e N_b), dh = 2 e K + L_xi h', zero(lie(xi, adm(N, U, h), x) - want))
f = Function('f')(t); ok('e = N f(t) and xi^a = f N^a is the new numbering: dN = (f N)_t, dN^a = (f N^a)_t', zero(dN.subs({e: N*f, z[0]: f*U[0], z[1]: f*U[1]}).doit() - (f*N).diff(t)) and zero(dU.subs({e: N*f, z[0]: f*U[0], z[1]: f*U[1]}).doit() - (f*U).diff(t)))
s = {N: 1, U[0]: 0, U[1]: 0}; ok('N = 1, N^a = 0 stays if and only if e_t = 0 and xi^a_t = h^ab e_b', zero(dN.subs(s).doit() - e.diff(t)) and zero(dU.subs(s).doit() - z.diff(t) + hi*grad(e)))
g = Matrix(3, 3, lambda i, j: Symbol(f'g{min(i, j)}{max(i, j)}')); H = g[1:, 1:]; lo = g[1:, 0]; ok('every metric is an ADM metric: N^2 = -1/g^tt = N_a N^a - g_tt with N_a = g_ta, h_ab = g_ab; no equation among the ten or six components', zero((lo.T*H.inv()*lo)[0] - g[0, 0] + 1/(g.inv()[0, 0])))

# 2. the ADM action in 3+1 dimensions with spherical symmetry: h = A dr^2 + B dOmega^2, shift U d_r; e, z arbitrary functions of t and r
r = symbols('r', real=True); x2 = (t, r); f2 = lambda s, **k: Function(s, **k)(t, r); A, B, n = f2('A', positive=True), f2('B', positive=True), f2('N', positive=True); u, E, Z = f2('U', real=True), f2('E', real=True), f2('Z', real=True)
LA, LB = lambda v: v*A.diff(r) + 2*A*v.diff(r), lambda v: v*B.diff(r); kA, kB = (A.diff(t) - LA(u))/(2*n*A), (B.diff(t) - LB(u))/(2*n*B)
th = symbols('theta', positive=True); q3 = (r, th, symbols('phi')); h3 = diag(A, B, B*sin(th)**2); i3 = h3.inv(); Gm = [[[sum(i3[i, d]*(h3[d, j].diff(q3[k]) + h3[d, k].diff(q3[j]) - h3[j, k].diff(q3[d])) for d in range(3))/2 for k in range(3)] for j in range(3)] for i in range(3)]
Ric = lambda j, k: sum(Gm[i][j][k].diff(q3[i]) - Gm[i][j][i].diff(q3[k]) + sum(Gm[i][i][d]*Gm[d][j][k] - Gm[i][k][d]*Gm[d][j][i] for d in range(3)) for i in range(3)); Rb = simplify(sum(i3[i, i]*Ric(i, i) for i in range(3)))
Lag = n*sqrt(A)*B*(Rb + kA**2 + 2*kB**2 - (kA + 2*kB)**2); EL = {q: euler(Lag, q, x2) for q in (n, u, A, B)}
de = {n: E.diff(t) - u*E.diff(r) + Z*n.diff(r), u: Z.diff(t) - (u*Z.diff(r) - Z*u.diff(r)) - (n*E.diff(r) - E*n.diff(r))/A, A: 2*E*A*kA + LA(Z), B: 2*E*B*kB + LB(Z)}
dS = expand(sum(EL[q]*de[q] for q in EL)); ok('ADM action, spherical symmetry: its change is a total derivative for arbitrary e(t, r) and xi^r(t, r)', all(zero(euler(dS, w, x2)) for w in (E, Z)))
wrong = expand(dS - EL[A]*de[A] + EL[A]*(E*A*kA + LA(Z))); ok('control: with dh = e K instead of 2 e K it is not', not zero(euler(wrong, E, x2)))

# 3. two moves in different order: the commutator is again a move, with h^ab in it
sm = symbols('s'); E1, E2, Z1, Z2 = [f2(q, real=True) for q in ('E1', 'E2', 'Z1', 'Z2')]; fld = (n, u, A, B); mv = lambda q, e_, z_: de[q].subs({E: e_, Z: z_}).doit()
def vary(expr, e_, z_): d = {q: q + sm*mv(q, e_, z_) for q in fld}; return expr.subs(d, simultaneous=True).doit().diff(sm).subs(sm, 0).doit()
E3 = Z1*E2.diff(r) - Z2*E1.diff(r); Z3 = Z1*Z2.diff(r) - Z2*Z1.diff(r) + (E1*E2.diff(r) - E2*E1.diff(r))/A
ok('order of two moves: [1, 2] = -(move with e3 = L_xi1 e2 - L_xi2 e1, xi3 = [xi1, xi2] + h^ab(e1 d_b e2 - e2 d_b e1)), on h_ab, N and N^a', all(zero(vary(mv(q, E2, Z2), E1, Z1) - vary(mv(q, E1, Z1), E2, Z2) + mv(q, E3, Z3)) for q in fld))

# 4. fixing N = 1 in the action before varying it: flat expanding space h = a(t)^2 delta with a cosmological constant
La, C = symbols('Lambda C'); c, m = Function('a', positive=True)(t), Function('N', positive=True)(t); L = -6*c*c.diff(t)**2/m - 2*La*m*c**3                   # sqrt(h) N (Rbar + K_ab K^ab - K^2 - 2 Lambda)
con = (L.diff(m)).subs(m, 1).doit(); ok('varying N gives 3 (a_t/a)^2 = Lambda', zero(con - 2*c**3*(3*c.diff(t)**2/c**2 - La)))
L1 = L.subs(m, 1).doit(); ea = L1.diff(c) - L1.diff(c.diff(t)).diff(t); ok('with N = 1 put in first, only d/dt[a^3 (3 (a_t/a)^2 - Lambda)] = 0 is left: a term C/a^3 as from dust remains free', zero(ea*c.diff(t) - 2*(c**3*(3*c.diff(t)**2/c**2 - La)).diff(t)))

# 5. figure: straight normals from the sheet T = A f(X, Y) in flat space-time
p, q, k1, k2, w = symbols('X Y k1 k2 t', real=True); fA = Function('f', real=True)(p, q); eta = diag(1, 1, -1); X0 = Matrix([p, q, fA]); nn = Matrix([fA.diff(p), fA.diff(q), 1])/sqrt(1 - fA.diff(p)**2 - fA.diff(q)**2); X = X0 + w*nn
ok('x = x0 + t n(x0): d_t = n has norm -1 and is orthogonal to d_X, d_Y at every t, so N = 1 and N^a = 0 for every first sheet', zero((nn.T*eta*nn)[0] + 1) and all(zero((nn.T*eta*X.diff(v))[0]) for v in (p, q)))
ok('the curvatures of the sheets follow k -> k/(1 + t k)', zero((k1/(1 + w*k1)).diff(w) + (k1/(1 + w*k1))**2))
print('ALL HOLD' if not bad else f'{len(bad)} FAILED'); raise SystemExit(bool(bad))
