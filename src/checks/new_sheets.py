# Exact checks: a change of coordinates t' = tau(t, y) that does not respect the sheets.  D = N^alpha d_alpha tau, v^2 = h^ab tau_a tau_b/D^2.
from sympy import *
bad = []
def zero(e): return all(simplify(expand(together(w.doit()))) == 0 for w in (e if isinstance(e, MatrixBase) else Matrix([e])))
def ok(s, b): print(('PASS ' if b else 'FAIL ') + s, flush=True); bad.append(s) if not b else None
def adm(N, U, h): L = h*U; n = len(U); return Matrix(n + 1, n + 1, lambda i, j: h[i - 1, j - 1] if i and j else (L[max(i, j) - 1] if i or j else -N**2 + (U.T*L)[0]))
# at one event everything is a number: N, N^a, h_ab and the derivatives of tau are independent symbols.  New labels y' = y.
N, tt = symbols('N tau_t', positive=True); U, d = Matrix(symbols('U1 U2', real=True)), Matrix(symbols('tau_1 tau_2', real=True)); h1, h2, h3 = symbols('h1 h2 h3', real=True); h = Matrix([[h1, h2], [h2, h3]]); hi = h.inv()
g = adm(N, U, h); J = Matrix([[tt, d[0], d[1]], [0, 1, 0], [0, 0, 1]]); gn = J.inv().T*g*J.inv(); gni = J*g.inv()*J.T; D = (tt - (U.T*d)[0])/N; p2 = (d.T*hi*d)[0]
ok("g't't' = -D^2 + h^ab tau_a tau_b = -D^2 (1 - v^2), so 1/N'^2 = D^2 (1 - v^2)", zero(gni[0, 0] + D**2 - p2))
Np2 = 1/(D**2 - p2); ok("N'^a = N'^2 (D N^a/N + h^ab tau_b)", zero(-gni[0, 1:].T/gni[0, 0] - Np2*(D*U/N + hi*d)))
ok("h'_ab = h_ab - (N_a tau_b + N_b tau_a)/tau_t + g_tt tau_a tau_b/tau_t^2 = g(E'_a, E'_b), E'_a = E_a - (tau_a/tau_t) d_t", zero(gn[1:, 1:] - (h - ((h*U)*d.T + d*(h*U).T)/tt + g[0, 0]*d*d.T/tt**2)))
n = Matrix([1/N, -U[0]/N, -U[1]/N]); low = -Matrix([tt, d[0], d[1]]); up = g.inv()*low; w = -hi*d/D                                            # new normal divided by N'
ok("new normal = gamma (N^alpha + w^a E_a) with w^a = -h^ab tau_b/D and gamma = N' D = 1/sqrt(1 - v^2)", zero(up - D*(n + Matrix([0, w[0], w[1]]))) and zero((w.T*h*w)[0] - p2/D**2))
S = Matrix(3, 3, lambda i, j: Symbol(f'G{min(i, j)}{max(i, j)}')); E = Matrix([[0, 0], [1, 0], [0, 1]]); V = n + E*w; ok("G(N', N') = gamma^2 (G_NN + 2 w^a G_aN + w^a w^b G_ab): the new constraint contains the old evolution equations", zero((V.T*S*V)[0] - (n.T*S*n)[0] - 2*(w.T*E.T*S*n)[0] - (w.T*E.T*S*E*w)[0]))
wa, wb = symbols('w_a w_b'); Q = expand((V.T*S*V)[0].subs({U[0]: 0, U[1]: 0, N: 1, h1: 1, h2: 0, h3: 1}).subs({d[0]: -wa*tt, d[1]: -wb*tt})); ok('if G(N, N) = 0 for the normal of every sheet through an event, all components of G vanish there', solve(Poly(Q, wa, wb).coeffs(), list(set(S)), dict=True) == [{k: 0 for k in set(S)}])
# examples in flat space-time, old sheets T = const
v = symbols('v', real=True); fx, fy = symbols('f_x f_y', real=True); fl = {N: 1, U[0]: 0, U[1]: 0, h1: 1, h2: 0, h3: 1}; ga = 1/sqrt(1 - v**2); T, X = symbols('T X', real=True)
Lb = Matrix([[ga, -ga*v], [-ga*v, ga]]); ok('boost: with X\' = gamma (X - v T) the metric is again -dT\'^2 + dX\'^2, so N\' = 1 and no shift, on tilted sheets', zero(Lb.inv().T*diag(-1, 1)*Lb.inv() - diag(-1, 1)))
hl = {**fl, tt: 1, d[0]: -fx, d[1]: -fy}; W = 1 - fx**2 - fy**2; ok("t' = T - f(X, Y): N' = 1/sqrt(1 - |df|^2), N'^a = -N'^2 f_a, h' = delta - f_a f_b, v = |df|", zero(Np2.subs(hl) - 1/W) and zero((Np2*(D*U/N + hi*d)).subs(hl) + Matrix([fx, fy])/W) and zero(gn[1:, 1:].subs(hl) - (eye(2) - Matrix([fx, fy])*Matrix([[fx, fy]]))))
ok("t' = T + X: g't't' = 0, null sheets, no lapse;  t' = T/2 + X: g't't' = 3/4 > 0, timelike surfaces", gni[0, 0].subs({**fl, tt: 1, d[0]: 1, d[1]: 0}) == 0 and gni[0, 0].subs({**fl, tt: Rational(1, 2), d[0]: 1, d[1]: 0}) == Rational(3, 4))
# black hole: static sheets T = const and flat sheets t = T + int v/(1 - v^2) dR, v = sqrt(2M/R).  Only T, R matter.
R, m = symbols('R M', positive=True); u = sqrt(2*m/R); f = 1 - 2*m/R; J = Matrix([[1, u/f], [0, 1]]); g2 = diag(-f, 1/f); G = J.inv().T*g2*J.inv()
ok('black hole: the flat sheets have N = 1, N^R = v, h_RR = 1', zero(G - Matrix([[-1 + u**2, u], [u, 1]])))
ok('black hole: v^2 = h^RR tau_R^2/D^2 = 2M/R: the two normals differ by a boost with sqrt(2M/R), which reaches 1 at the horizon', zero(f*(u/f)**2/(1/f) - 2*m/R))
r = symbols('r', positive=True); q3 = (r, *symbols('theta phi', positive=True)); al = Function('A')(r)
def scal(h, y):
    i3 = h.inv(); k = range(3); Gm = [[[sum(i3[i, s]*(h[s, a].diff(y[b]) + h[s, b].diff(y[a]) - h[a, b].diff(y[s])) for s in k)/2 for b in k] for a in k] for i in k]
    return simplify(sum(i3[a, a]*sum(Gm[i][a][a].diff(y[i]) - Gm[i][a][i].diff(y[a]) + sum(Gm[i][i][s]*Gm[s][a][a] - Gm[i][a][s]*Gm[s][a][i] for s in k) for i in k) for a in k))
ok('black hole: Rbar = 0 on the static sheets too, though they are curved (h_RR = 1/(1 - 2M/R))', scal(diag(1/(1 - 2*m/r), r**2, r**2*sin(q3[1])**2), q3) == 0)
# the sign of g_tt (is d_t timelike?) and the sign of g^tt (are the sheets spacelike?) are independent
Oo, y1, y2 = symbols('Omega y1 y2', real=True); ok('rotating labels: g_tt = -1 + Omega^2 r^2, g^tt = -1', zero(adm(1, Matrix([-Oo*y2, Oo*y1]), eye(2))[0, 0] + 1 - Oo**2*(y1**2 + y2**2)) and zero(adm(1, Matrix([-Oo*y2, Oo*y1]), eye(2)).inv()[0, 0] + 1))
ok('black hole, flat sheets: g_tt = -1 + 2M/R, positive inside the horizon, and g^tt = -1 everywhere', zero(G[0, 0] + f) and zero(G.inv()[0, 0] + 1))
ok('steep bump: g_t\'t\' = -1 for every slope, but g^t\'t\' = -1 + |df|^2 > 0 where |df| > 1', zero(gn[0, 0].subs(hl) + 1) and zero(gni[0, 0].subs(hl) + 1 - fx**2 - fy**2))
c1, c2, al = symbols('c1 c2 a', real=True); ok('the length of d_t depends on the labels, the lapse does not: any vector with V^a d_a t = 1 is N n + shift, with norm -N^2 + |shift|^2', zero((Matrix([1, c1, c2]).T*g*Matrix([1, c1, c2]))[0] - (-N**2 + ((U + Matrix([c1, c2])).T*h*(U + Matrix([c1, c2])))[0])))
ok('control: with w^a of the opposite sign the new normal is wrong', not zero(up - D*(n - Matrix([0, w[0], w[1]]))))
print('ALL HOLD' if not bad else f'{len(bad)} FAILED'); raise SystemExit(bool(bad))
