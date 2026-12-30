# Exact checks of the formulas in the notes under the figures (../notes), where the other files here do not cover them.  Vectors are ordered (T, X, Y).
from sympy import *
t, X, Y, c, s_, Om0 = symbols('t X Y c s Omega_0', real=True); x = (t, X, Y); M = Matrix; bad = []
def zero(e): return all(simplify(together(expand(q))) == 0 for q in (e if isinstance(e, MatrixBase) else M([e])))
def ok(s, b): print(('PASS ' if b else 'FAIL ') + s); bad.append(s) if not b else None

# the space-time of the curved figures: g = Om^2 eta, sheets T = F(t, X, Y), for every Om(X, Y) and F with |dF| < 1
F, Om = Function('F', real=True)(*x), Function('Omega', positive=True)(X, Y); p = M([F.diff(X), F.diff(Y)]); s2 = 1 - p.dot(p); s = sqrt(s2); eta = diag(-1, 1, 1); dl = M([0, Om.diff(X), Om.diff(Y)])/Om
n = M([1, p[0], p[1]])/(Om*s); N = Om*F.diff(t)/s; E = [M([p[0], 1, 0]), M([p[1], 0, 1])]; ip = lambda a, b: Om**2*(a.T*eta*b)[0]; h = M(2, 2, lambda i, j: ip(E[i], E[j]))
ok('curved figures: h_ab = Om^2 (delta_ab - F_a F_b), normal unit and orthogonal', zero(h - Om**2*(eye(2) - p*p.T)) and zero(ip(n, n) + 1) and zero(M([ip(n, e) for e in E])))
dt = M([F.diff(t), 0, 0]); b0 = -p*F.diff(t)/s2; ok('curved figures: d_t at fixed (X, Y) = N n - (F_t F^a/s^2) E_a, so labels with shift b move by dX^a/dt = F_t F_a/s^2 + b^a', zero(dt - N*n - E[0]*b0[0] - E[1]*b0[1]))
hi = h.inv(); G = lambda k, i, j: sum(hi[k, m]*(h[m, i].diff(x[j + 1]) + h[m, j].diff(x[i + 1]) - h[i, j].diff(x[m + 1])) for m in (0, 1))/2; L = h*b0
D = M(2, 2, lambda i, j: L[j].diff(x[i + 1]) - sum(G(k, i, j)*L[k] for k in (0, 1))); K = Om*hessian(F, (X, Y))/s + h*(p[0]*dl[1] + p[1]*dl[2])/(Om*s)
def zpoint(e):                                             # polynomial identity in the derivatives of F and Om: treat them as independent symbols
    e = e.doit(); at = sorted(e.atoms(Derivative), key=lambda d: -d.derivative_count); sub = {d: Symbol(f'q{i}', real=True) for i, d in enumerate(at)}; sub.update({F: Symbol('F0', real=True), Om: Om0}); e = e.subs(at and [(d, sub[d]) for d in at]).subs({F: sub[F], Om: Om0})
    w, num = Symbol('w', positive=True), None; a, b = [sub.get(F.diff(v), 0) for v in (X, Y)]; e = e.subs(sqrt(-a**2 - b**2 + 1), w).subs(sqrt(1 - a**2 - b**2), w); num = numer(together(e)); return rem(expand(num), w**2 - 1 + a**2 + b**2, w) == 0
ok('curved figures: K_ab = Om F_ab/s + h_ab F^c d_c ln Om/(Om s) equals (d_t h - L_N h)/2N', all(zpoint((h[i, j].diff(t) - D[i, j] - D[j, i])/(2*N) - K[i, j]) for i, j in ((0, 0), (0, 1), (1, 1))))

print('controls, wrong sign of K_ab and missing Om-term rejected:', not zpoint((h[0, 0].diff(t) - 2*D[0, 0])/(2*N) + K[0, 0]), not zpoint((h[0, 0].diff(t) - 2*D[0, 0])/(2*N) - Om*F.diff(X, 2)/s))

# conformally flat space-time: covariant derivative of W along V, as used to carry the normal and for the geodesic
g = Om**2*eta; gi = g.inv(); V, W = M(symbols('V0:3')), M(symbols('W0:3')); Gm = lambda k, i, j: sum(gi[k, m]*(g[m, i].diff(x[j]) + g[m, j].diff(x[i]) - g[i, j].diff(x[m])) for m in range(3))/2
ok('conformally flat: Gamma(V, W) = (V.dlnOm) W + (W.dlnOm) V - (V.W) dlnOm', zero(M([sum(Gm(k, i, j)*V[i]*W[j] for i in range(3) for j in range(3)) for k in range(3)]) - ((V.T*dl)[0]*W + (W.T*dl)[0]*V - (V.T*eta*W)[0]*eta*dl)))
# geodesic that starts tangent to a sheet: d^2 t/ds^2 = -Gamma^t_ab v^a v^b = -K_ab v^a v^b/N, hence delta t = -K_ab v^a v^b s^2/2N.  General 2+1 ADM metric at a point.
Nf, u1, u2, h1, h2, h3 = [Function(q, real=True)(*x) for q in ('N', 'u1', 'u2', 'h1', 'h2', 'h3')]; H = M([[h1, h2], [h2, h3]]); U = M([u1, u2]); Lo = H*U; g3 = M(3, 3, lambda i, j: H[i - 1, j - 1] if i and j else (Lo[max(i, j) - 1] if i or j else -Nf**2 + (U.T*Lo)[0])); gt = M([-1, u1, u2])/Nf**2; Hi = H.inv()
Gt = lambda i, j: sum(gt[m]*(g3[m, i].diff(x[j]) + g3[m, j].diff(x[i]) - g3[i, j].diff(x[m])) for m in range(3))/2; Gb = lambda k, i, j: sum(Hi[k, m]*(H[m, i].diff(x[j + 1]) + H[m, j].diff(x[i + 1]) - H[i, j].diff(x[m + 1])) for m in (0, 1))/2; DU = lambda i, j: Lo[j].diff(x[i + 1]) - sum(Gb(k, i, j)*Lo[k] for k in (0, 1))
ok('geodesic tangent to a sheet: Gamma^t_ab = K_ab/N, so delta t = -K_ab v^a v^b s^2/2N', all(simplify(Gt(i + 1, j + 1) - (H[i, j].diff(t) - DU(i, j) - DU(j, i))/(2*Nf**2)) == 0 for i, j in ((0, 0), (0, 1), (1, 1))))

# flat sheets T = t + f
f = Function('f', real=True)(X, Y); q2 = 1 - f.diff(X)**2 - f.diff(Y)**2; q = sqrt(q2); m = M([1, f.diff(X), f.diff(Y)])/q; a1, a2, NN = symbols('a1 a2 N', real=True); sh = M([a1*f.diff(X) + a2*f.diff(Y), a1, a2]); d = NN*m + sh
ok('fixed label curve T = u N q + f(X(u), Y(u)) has the tangent N n + shift', zero(d[0] - NN*q - f.diff(X)*d[1] - f.diff(Y)*d[2]))
r = symbols('r', positive=True); sl = lambda A, w: 2*A/w*sqrt(w/2)*exp(-Rational(1, 2))                   # largest slope of A exp(-r^2/w), at r^2 = w/2
gA, gw = symbols('A w', positive=True); ok('hill A exp(-r^2/w): steepest at r^2 = w/2, slope A sqrt(2/(e w))', simplify(diff(r*exp(-r**2/gw), r).subs(r, sqrt(gw/2))) == 0 and simplify(sl(gA, gw) - gA*sqrt(2/(exp(1)*gw))) == 0)
ok('hills of chapters 5 and 8 are spacelike: A^2 * 2/(e w) < 1', (Rational(11, 20)**2*2/(exp(1)*Rational(13, 10)) < 1) == True and (Rational(7, 10)**2*2/exp(1) < 1) == True)
C, S_ = symbols('C S', real=True); fx, fy = symbols('f_x f_y', real=True); e1 = M([fx, 1, 0]); i3 = lambda a, b: (a.T*eta*b)[0]; e1 = e1/sqrt(i3(e1, e1)); e2 = M([fy, 0, 1]); e2 = e2 - i3(e2, e1)*e1; A1, A2 = C*e1 + S_*e2, -S_*e1 + C*e2
ok('normal plane figure: straight label lines in (X, Y) with the directions of E_a lift to the tangents E_a', all(zero(v[0] - fx*v[1] - fy*v[2]) for v in (A1, A2)) and zero(i3(e1, e2)) and zero(M([i3(M([1, fx, fy]), v) for v in (A1, A2)])))

# Hamiltonian constraint in 2+1: a hyperboloid
k1, k2, k3 = symbols('K11 K22 K12', real=True); u, v, w = (k1 + k2)/sqrt(2), (k1 - k2)/sqrt(2), sqrt(2)*k3; ok('K_ab K^ab - K^2 = v^2 + w^2 - u^2 = -2 det K', zero(k1**2 + k2**2 + 2*k3**2 - (k1 + k2)**2 - (v**2 + w**2 - u**2)) and zero(v**2 + w**2 - u**2 + 2*(k1*k2 - k3**2)))
# wormhole: rescaling the circles is a symmetry of the equations; surface of revolution
A, B, P, Q = [Function(n_, positive=True)(t, X) for n_ in 'ABPQ']; lam = symbols('lambda', positive=True); R = lambda A, B: -2/(sqrt(A)*sqrt(B))*diff(diff(sqrt(B), X)/sqrt(A), X)
rhs = lambda A, B, P, Q: (2*P, 2*Q, -A*(R(A, B)/2 + (P/A + Q/B)*P/A - 2*(P/A)**2 + 2), -B*(R(A, B)/2 + (P/A + Q/B)*Q/B - 2*(Q/B)**2 + 2)); a, b = rhs(A, B, P, Q), rhs(A, lam**2*B, P, lam**2*Q)
ok('wormhole: B -> c^2 B, Q -> c^2 Q maps solutions to solutions', all(simplify((b[i] - k*a[i]).doit()) == 0 for i, k in enumerate((1, lam**2, 1, lam**2))))
rp, al, rho = symbols('r_p a rho', positive=True); qq = rp*cosh(al*rho); ok('wormhole sheet: -2 q\'\'/q = -2 a^2, and |q\'| < 1 up to sinh(a rho) = 1/(a r_+)', simplify(-2*qq.diff(rho, 2)/qq + 2*al**2) == 0 and simplify(qq.diff(rho).subs(rho, asinh(1/(al*rp))/al) - 1) == 0)
# shells and walls
f_ = Function('f')(r); psi = f_/r; ok('shell: Pi = f\'/R and Phi = f\'/R - f/R^2', simplify(psi.diff(r) - (f_.diff(r)/r - f_/r**2)) == 0)
T, nu = symbols('T nu', real=True); al_ = symbols('phi', real=True); Rw = 1 + nu*T; w3 = M([T, Rw*cos(al_), Rw*sin(al_)]); J = w3.jacobian((T, al_)); ok('cone walls: det h_B = -(1 - nu^2) R^2', zero((J.T*eta*J).det() + (1 - nu**2)*Rw**2))
phi = symbols('phi', positive=True)
# K of a sheet or wall under g = Om^2 g0:  k -> (k0 + r.dlnOm)/Om per dimension of a curve;  the acceleration of n = n0/Om:  r.a -> (r0.a0 + r0.dlnOm)/Om
N0 = M([cosh(phi), sinh(phi), 0]); r0 = M([sinh(phi), cosh(phi), 0]); y0 = M([0, 0, 1]); Gam = lambda V, W: (V.T*dl)[0]*W + (W.T*dl)[0]*V - (V.T*eta*W)[0]*eta*dl; e = eta
acc = Gam(N0, N0) - (N0.T*dl)[0]*N0; ok('wall colours: r.a = (r0.a0 + r0.dlnOm)/Om', zero((r0.T*e*acc)[0] - (r0.T*dl)[0]))
ks = Gam(y0, r0) - (y0.T*dl)[0]*r0; ok('wall colours: k_S = (k0 + r0.dlnOm)/Om', zero((y0.T*e*ks)[0] - (r0.T*dl)[0]))
Rr, mm, dT, dp = symbols('R m dt dphi', positive=True); n_ = sqrt(1 - 2*mm/Rr); st = symbols('omega', real=True); b1 = M([0, Rr*dp]); b2 = M([n_*dT, Rr*st*dT]); ok('tiles: area of the slanted tile = N dt R dphi for every shift', zero(M.hstack(b1, b2).det() + n_*dT*Rr*dp))
# waves: the constraint removes Rbar from the evolution equation; the drawn curvature
Pi, KK, tr, D2, La, hh = symbols('Pi KK K D2 Lambda h'); Rb = Pi**2 + D2 + 2*La - tr**2 + KK; ok('waves: Rbar/2 - 2 Lambda = (Pi^2 + |D psi|^2 - K^2 + K_ij K^ij)/2 - Lambda', zero(Rb/2 - 2*La - ((Pi**2 + D2 - tr**2 + KK)/2 - La)))
# collapse: lapse equation of the simulation, light rays
tt = symbols('t', real=True); mf = Function('m', positive=True)(tt, r); NL = Function('N', positive=True)(tt, r); vv = sqrt(2*mf/r); gg = M([[-NL**2*(1 - vv**2), NL*vv], [NL*vv, 1]]); ok('collapse: light rays dR/dt = N (+-1 - v)', all(zero((M([[1, NL*(k - vv)]])*gg*M([1, NL*(k - vv)]))[0]) for k in (1, -1)))
# normals: the difference of two unit timelike vectors at one event is tangent to the sheet up to second order in the angle between them
et_, be_ = symbols('eta beta', real=True); nn = M([1, 0, 0]); WW = M([cosh(et_), sinh(et_)*cos(be_), sinh(et_)*sin(be_)]); dN = nn - WW; mk = lambda a, b: (a.T*eta*b)[0]
ok('normals: for unit n and W, n.(n - W) = (n - W)^2/2 = cosh(eta) - 1, which has no term of first order', zero(mk(WW, WW) + 1) and zero(mk(nn, dN) - mk(dN, dN)/2) and zero(mk(nn, dN) - (cosh(et_) - 1)) and (cosh(et_) - 1).diff(et_).subs(et_, 0) == 0)
print('ALL HOLD' if not bad else f'{len(bad)} FAILED'); raise SystemExit(bool(bad))
