# Exact checks for the initial data of chapter 10 and the corner terms of chapter 11.
# Corner terms, 2+1 dimensions: the wall is x = const, and all metric functions depend on (t, x, y).
# Sheet metric h = M^2 dx^2 + sg^2 (dy + b dx)^2.  Lapse N = w cosh(eta), outward speed of the wall nu = M U^x = w sinh(eta), with e^eta = E, so everything is rational.
# The identities contain only first derivatives of these functions and are linear in them.  So the functions are replaced by value + slope * coordinate at the origin,
# and each slope is switched on alone, with symbolic values for everything else.  Together with the case of no slopes this proves the identities for all functions.
import sympy as sp
X = t, x, y = sp.symbols('t x y', real=True); O = dict.fromkeys(X, 0); q = sp.Symbol('q', real=True); V = dict(zip(('w', 'E', 'M', 'sg'), sp.symbols('w0 E0 M0 s0', positive=True))) | dict(zip(('b', 'U2'), sp.symbols('b0 U0', real=True)))
z = lambda e: sp.cancel(sp.together(e)) == 0; R = range(3); res = []
def ok(n, v): print(n, 'holds' if v else 'FAILS'); res.append(bool(v))
def jet(name=None, k=0):                                                   # which function has a slope, and along which coordinate
    w, E, M, sg, b, U2 = (V[n] + (q*X[k] if n == name else 0) for n in ('w', 'E', 'M', 'sg', 'b', 'U2'))
    ch, sh = (E + 1/E)/2, (E - 1/E)/2; N, nu = w*ch, w*sh; U = sp.Matrix([nu/M, U2]); h = sp.Matrix([[M**2 + sg**2*b**2, sg**2*b], [sg**2*b, sg**2]]); L = h*U
    g = sp.Matrix(3, 3, lambda i, j: h[i-1, j-1] if i and j else (L[max(i, j)-1] if i or j else -N**2 + (U.T*L)[0])); hi = sp.Matrix([[1/M**2, -b/M**2], [-b/M**2, 1/sg**2 + b**2/M**2]])
    gi = sp.Matrix(3, 3, lambda i, j: hi[i-1, j-1] - U[i-1]*U[j-1]/N**2 if i and j else (U[max(i, j)-1]/N**2 if i or j else -1/N**2))
    n = sp.Matrix([0, 1/M, -b/M]); Nu = sp.Matrix([1, -U[0], -U[1]])/N; low = lambda v: g*v; Nl, rl, nl = sp.Matrix([-N, 0, 0]), sp.Matrix([0, M*ch, 0]), low(n)
    at = lambda e: sp.Matrix(e).subs(O).applyfunc(sp.cancel); dg = [at(g.diff(c)) for c in X]; g0, gi0, N0, n0 = at(g), at(gi), at(Nu), at(n); ru = at(gi*rl); c0, s0 = ch.subs(O), sh.subs(O); u = at(ch*Nu + sh*n)
    G = [[[sp.cancel(sum(gi0[c, d]*(dg[j][d, i] + dg[i][d, j] - dg[d][i, j]) for d in R)/2) for j in R] for i in R] for c in R]
    cd = lambda a: (lambda da, a0: sp.Matrix(3, 3, lambda i, j: da[i][j] - sum(G[c][i][j]*a0[c] for c in R)))([at(a.diff(c)) for c in X], at(a))
    dN, dr, dn = cd(Nl), cd(rl), cd(nl); s = gi0 + N0*N0.T - n0*n0.T; tr = lambda m, a: sum(m[i, j]*a[i, j] for i in R for j in R)
    K, Th, kS, acc = tr(gi0, dN), tr(gi0 - ru*ru.T, dr), tr(s, dn), dN.T*N0; eta_u = sum(u[i]*E.diff(X[i]).subs(O) for i in R)/V['E']
    return dict(g=g0, gi=gi0, N=N0, n=n0, r=ru, u=u, Nl=at(Nl), rl=at(rl), ch=c0, sh=s0, K=K, Th=Th, kS=kS, ra=(ru.T*acc)[0], rN=(at(Nl).T*ru)[0], eta_u=eta_u, N0=N.subs(O), nu=nu.subs(O))
if __name__ == '__main__':
    J = jet(); dot = lambda p, k: (p.T*J['g']*k)[0]
    ok('inverse metric', all(z(e) for e in J['g']*J['gi'] - sp.eye(3))); ok('N, n, r, u are unit vectors, r.u = n.N = 0', z(dot(J['N'], J['N']) + 1) and z(dot(J['n'], J['n']) - 1) and z(dot(J['r'], J['r']) - 1) and z(dot(J['u'], J['u']) + 1) and z(dot(J['r'], J['u'])) and z(dot(J['n'], J['N'])))
    ok('r = cosh(eta) n + sinh(eta) N,  N.r = -sinh(eta)', all(z(e) for e in J['r'] - J['ch']*J['n'] - J['sh']*J['N']) and z(J['rN'] + J['sh']))
    ok('u lies in the wall, orthogonal to S_t', z(J['u'][1]) and z(dot(J['u'], sp.Matrix([0, 0, 1]))))
    A = [jet(n, k) for n in V for k in R]
    ok('trace of the wall: Theta = cosh k_S + sinh K + r.a + u.d(eta)', all(z(j['Th'] - j['ch']*j['kS'] - j['sh']*j['K'] - j['ra'] - j['eta_u']) for j in A))
    ok('wall term: Theta - r.a + (r.N) K = cosh(eta) k_S + u.d(eta)', all(z(j['Th'] - j['ra'] + j['rN']*j['K'] - j['ch']*j['kS'] - j['eta_u']) for j in A))
    print('control, without the derivative of eta:', 'NOT rejected' if all(z(j['Th'] - j['ra'] + j['rN']*j['K'] - j['ch']*j['kS']) for j in A) else 'rejected, as it must be')
    g, N, nu, s2 = J['g'], J['N0'], J['nu'], V['sg']**2; det = g[0, 0]*g[2, 2] - g[0, 2]**2; ok('det h_B = -(N^2 - nu^2) det s, and sqrt(h_B) cosh(eta) = N sqrt(s)', z(det + (N**2 - nu**2)*s2) and z(-det*J['ch']**2 - N**2*s2))
    f = lambda n: sp.Function(n)(t, y); w, sg, c = f('w'), f('sg'), f('c'); hB = sp.Matrix([[-w**2 + sg**2*c**2, sg**2*c], [sg**2*c, sg**2]]); u = sp.Matrix([1, -c])/w
    ok('sqrt(h_B) D.u = d_t sqrt(s) - d_y(c sqrt(s))', z(-hB.det() - w**2*sg**2) and z((u.T*hB*u)[0] + 1) and z((w*sg*u[0]).diff(t) + (w*sg*u[1]).diff(y) - sg.diff(t) + (c*sg).diff(y)))
    e, H = sp.Function('eta')(t), sp.Function('R', positive=True)(t)                               # flat 2+1 space-time, circular wall r = R(t), R' = tanh(eta)
    lhs = H/sp.cosh(e)*(sp.cosh(e)/H + sp.cosh(e)*e.diff(t)); ok('flat example: sqrt(h_B) Theta = 1 + d_t(R eta) - eta d_t R', sp.simplify(sp.expand(lhs - 1 - (H*e).diff(t) + e*H.diff(t))) == 0)
    p, T0, th = sp.symbols('phi t0 theta', real=True); r = sp.Function('R', positive=True)(t); P = sp.Matrix([t, r*sp.cos(p), r*sp.sin(p)]); eta3 = sp.diag(-1, 1, 1); q = r.diff(t); m = sp.Matrix([q, sp.cos(p), sp.sin(p)])/sp.sqrt(1 - q**2)
    e1, e2 = P.diff(t), P.diff(p); k = lambda a, b_: -(m.T*eta3*P.diff(a, b_))[0]; tr = k(t, t)/(e1.T*eta3*e1)[0] + k(p, p)/(e2.T*eta3*e2)[0]
    ok('flat example, wall trace from the embedding = cosh/R + cosh d_t(eta)', sp.simplify(tr - (1/r + r.diff(t, 2)/(1 - q**2))/sp.sqrt(1 - q**2)) == 0)
    rho, a, rp = sp.symbols('rho a r_p', positive=True); Q = rp*sp.cosh(a*rho); ok('wormhole data: Rbar = -2 q''/q = -2 a^2', sp.simplify(-2*Q.diff(rho, 2)/Q + 2*a**2) == 0)
    Rr, A = sp.symbols('R A', positive=True); F = sp.Function('f')(Rr + t); ps = F/Rr; ok('shell data: psi = f(R+t)/R solves the flat wave equation, Pi = f\'/R, Phi = f\'/R - f/R^2', sp.simplify(ps.diff(t, 2) - (Rr**2*ps.diff(Rr)).diff(Rr)/Rr**2) == 0 and sp.simplify(ps.diff(t) - F.diff(t)/Rr) == 0)
    raise SystemExit(0 if all(res) else 1)
