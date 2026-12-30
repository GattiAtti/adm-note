# Exact checks of the formulas in chapters 9 and 11 that the other files do not cover.  2+1 dimensions unless stated.
import random
from multiprocessing import Pool
import sympy as sp
ok = lambda n, b: (print(n, 'holds' if b else 'FAILS'), b)[1]; res = []
Q = lambda r: sp.Rational(random.randint(-9, 9), random.randint(2, 7)) if r else 0
random.seed(3); X = t, y1, y2 = sp.symbols('t y1 y2')
def ricci(g, x):                                              # Ricci tensor at the origin of the coordinates x
    n = len(x); o = dict.fromkeys(X, 0); gi = g.inv(); G = [[[sum(gi[c, d]*(g[d, a].diff(x[b]) + g[d, b].diff(x[a]) - g[a, b].diff(x[d])) for d in range(n))/2 for b in range(n)] for a in range(n)] for c in range(n)]
    G0 = [[[G[c][a][b].subs(o) for b in range(n)] for a in range(n)] for c in range(n)]; dG = lambda c, a, b, k: G[c][a][b].diff(x[k]).subs(o)
    return sp.Matrix(n, n, lambda a, b: sum(dG(c, a, b, c) - dG(c, a, c, b) + sum(G0[c][c][d]*G0[d][a][b] - G0[c][b][d]*G0[d][a][c] for d in range(n)) for c in range(n))), G0
def point(sign=1):                                            # evolution equation and constraints for a random 2-jet: N, N^a, h_ab general quadratic polynomials
    mon = [1, *X, *[a*b for i, a in enumerate(X) for b in X[i:]]]; P = lambda c0: c0 + sum(Q(1)*m for m in mon[1:]); y = X[1:]; o = dict.fromkeys(X, 0)
    N, U = P(sp.Rational(3, 2)), sp.Matrix([P(Q(1)), P(Q(1))]); q = P(sp.Rational(1, 3)); h = sp.Matrix([[P(2), q], [q, P(sp.Rational(5, 4))]]); L = h*U
    g = sp.Matrix(3, 3, lambda i, j: h[i-1, j-1] if i and j else (L[max(i, j)-1] if i or j else -N**2 + (U.T*L)[0])); hi = h.inv()
    Gb = lambda c, a, b: sum(hi[c, d]*(h[d, a].diff(y[b]) + h[d, b].diff(y[a]) - h[a, b].diff(y[d])) for d in (0, 1))/2
    lie = lambda T: sp.Matrix(2, 2, lambda a, b: sum(U[c]*T[a, b].diff(y[c]) + T[c, b]*U[c].diff(y[a]) + T[a, c]*U[c].diff(y[b]) for c in (0, 1)))
    K = (h.diff(t) - lie(h))/(2*N); R3, _ = ricci(g, X); R2, _ = ricci(h, y); tr = (hi*K).trace(); KK = K*hi*K; e = lambda M: sp.Matrix(M).subs(o)
    DD = sp.Matrix(2, 2, lambda a, b: N.diff(y[a], y[b]) - sum(Gb(c, a, b)*N.diff(y[c]) for c in (0, 1)))
    rhs = e(DD) - N.subs(o)*(R2 + sign*e(tr*K) - 2*e(KK) - R3[1:, 1:]) + e(lie(K)); evo = e(K.diff(t)) == rhs
    g0 = e(g); gi = g0.inv(); R = (gi*R3).trace(); Ein = R3 - g0*R/2; nu = sp.Matrix([1, -U[0].subs(o), -U[1].subs(o)])/N.subs(o)
    Kt = K.subs(o); ham = (nu.T*Ein*nu)[0] == ((hi.subs(o)*R2).trace() + tr.subs(o)**2 - (hi*KK).trace().subs(o))/2
    M = hi*K; dM = lambda a: sum(M[b, a].diff(y[b]) + sum(Gb(b, b, c)*M[c, a] - Gb(c, b, a)*M[b, c] for c in (0, 1)) for b in (0, 1)) - tr.diff(y[a])
    return evo, ham, all((Ein[a+1, :]*nu)[0] == dM(a).subs(o) for a in (0, 1))
def written_out(extra=0):                                     # 3+1: curvature of h_ab in terms of the metric, first (d) and second (s) derivatives general; h_ab = delta_ab at the point by a linear change of the labels
    I = range(3); d = lambda a, b, c: sp.Symbol(f'd{a}_{min(b, c)}{max(b, c)}'); s = lambda a, b, c, e: sp.Symbol(f's{min(a, b)}{max(a, b)}_{min(c, e)}{max(c, e)}')
    G = lambda c, a, b: (d(a, c, b) + d(b, c, a) - d(c, a, b))/2; dG = lambda k, c, a, b: (s(k, a, c, b) + s(k, b, c, a) - s(k, c, a, b))/2 - sum(d(k, c, e)*G(e, a, b) for e in I)
    R = sum(dG(c, c, a, a) - dG(a, c, a, c) + sum(G(c, c, e)*G(e, a, a) - G(c, a, e)*G(e, a, c) for e in I) for a in I for c in I)
    v = [sum(d(a, b, b) for b in I) for a in I]; w = [sum(d(b, b, a) for b in I) for a in I]; q = sp.Rational
    return sp.expand(R - sum(s(a, b, a, b) - s(a, a, b, b) for a in I for b in I) - sum(q(3, 4)*d(a, b, c)**2 - d(a, b, c)*d(b, a, c)/2 for a in I for b in I for c in I) + sum((q(1, 4) + extra)*v[a]**2 - v[a]*w[a] + w[a]**2 for a in I)) == 0
def matter(sign=1):                                           # 3+1: spatial Ricci tensor from G + Lam g = 8 pi G T, for general N, N^a, h_ab and T_{alpha beta}; c = 8 pi G
    n, c, Lam = sp.symbols('N c Lam'); U = sp.Matrix(sp.symbols('U1:4')); sy = lambda s, m: sp.Matrix(m, m, lambda i, j: sp.Symbol(f'{s}{min(i, j)}{max(i, j)}'))
    h, T = sy('h', 3), sy('T', 4); L = h*U; hi = h.adjugate()/h.det(method='berkowitz'); I = range(3)
    g = sp.Matrix(4, 4, lambda i, j: h[i-1, j-1] if i and j else (L[max(i, j)-1] if i or j else -n**2 + (U.T*L)[0]))
    gi = sp.Matrix(4, 4, lambda i, j: hi[i-1, j-1] - U[i-1]*U[j-1]/n**2 if i and j else (U[max(i, j)-1]/n**2 if i or j else -1/n**2)); zero = lambda e: sp.cancel(sp.together(e)) == 0
    if sign != 1: at = {s: Q(1) + 11 for s in (*g.free_symbols, *T.free_symbols)}; return ((nu := sp.Matrix([1, *(-U)])/n) and sum(gi[i, j]*T[i, j] for i in range(4) for j in range(4)) - sum(hi[a, b]*T[a+1, b+1] for a in I for b in I) + sign*(nu.T*T*nu)[0]).subs(at) == 0
    nu = sp.Matrix([1, *(-U)])/n; rho = (nu.T*T*nu)[0]; S = sum(hi[a, b]*T[a+1, b+1] for a in I for b in I); trT = sum(gi[i, j]*T[i, j] for i in range(4) for j in range(4))
    inv = all(zero(x) for x in g*gi - sp.eye(4)); Tr = sp.Symbol('Tr'); r = c*(Tr - 2*Tr) + 4*Lam                              # trace of R_ab = c (T_ab - g_ab Tr/2) + Lam g_ab, with g^ab g_ab = 4
    field = sp.expand(-c*Tr/2 + Lam - r/2 + Lam) == 0                                                                      # coefficient of g_ab in R_ab - g_ab R/2 + Lam g_ab - c T_ab
    return inv and field and zero(trT - (S - sign*rho))
def f_of_R(sixth=sp.Rational(1, 6)):                           # 3+1: momenta of sqrt(g) (phi R - V), general h_ab and velocities; the common factor sqrt h is left out
    I = range(3); sy = lambda s: sp.Matrix(3, 3, lambda i, j: sp.Symbol(f'{s}{min(i, j)}{max(i, j)}')); h, k = sy('h'), sy('k'); n, phi, pd, w, Rb, V = sp.symbols('n phi pd w Rb V'); hi = h.adjugate()/h.det(method='berkowitz')
    full = sixth == sp.Rational(1, 6); at = {} if full else {s: Q(1) + 11 for s in (*h.free_symbols, *k.free_symbols, n, phi, pd, w)}         # a control needs one exact point only
    zero = lambda e: sp.cancel(sp.together(e.subs(at))) == 0; K = k/(2*n); Ku = hi*K*hi; tr = (hi*K).trace(); pn = (pd - w)/n                          # w = N^a d_a phi; k_ab = 2 N K_ab = dh_ab/dt - L_N h_ab
    Lag = n*(phi*(Rb + (Ku*K).trace() - tr**2) - 2*tr*pn - V); mom = phi*(Ku - hi*tr) - hi*pn; pphi = -2*tr
    A = full and all(zero(Lag.diff(k[a, b])/(1 if a == b else 2) - mom[a, b]) for a in I for b in range(a, 3)) and zero(Lag.diff(pd) - pphi)
    low = phi*(K - h*tr) - h*pn; p = -2*phi*tr - 3*pn; B = zero((hi*low).trace() - p) and all(zero(K[a, b] - (low[a, b] - h[a, b]*p/3)/phi + sixth*h[a, b]*pphi) for a in I for b in range(a, 3))
    return A, B
def f_of_R_Lagrangian():                                      # the same Lagrangian from the Ricci tensor, up to total derivatives: (a) N(t), h_ab = a(t)^2 delta_ab; (b) N(y), h_ab = delta_ab
    z = sp.Symbol('y3'); x = (*X, z); a0, a1, a2, n0, n1, p0, p1 = sp.symbols('a0 a1 a2 n0 n1 p0 p1'); a, n, p = a0 + a1*t + a2*t**2/2, n0 + n1*t, p0 + p1*t; o = {t: 0, y1: 0, y2: 0, z: 0}
    R4 = lambda g: (g.subs(o).inv()*ricci(g, x)[0]).trace(); H = a.diff(t)/(a*n); L = n*a**3*(p*(3 - 9)*H**2 - 6*H*p.diff(t)/n)
    A = sp.cancel((n*a**3*p).subs(o)*R4(sp.diag(-n**2, a**2, a**2, a**2)) - (L + (6*a**2*a.diff(t)*p/n).diff(t)).subs(o)) == 0
    b = sp.symbols('b0:4'); m = n0 + b[0]*y1 + b[1]*y1**2/2 + b[2]*y1*y2 + b[3]*y2**2/2; q = p0 + p1*y1 + a1*y2; Y = (y1, y2)
    return A and sp.cancel((m*q).subs(o)*R4(sp.diag(-m**2, 1, 1, 1)) - sum(2*m.diff(u)*q.diff(u) - (2*q*m.diff(u)).diff(u) for u in Y).subs(o)) == 0
def jet(a): random.seed(a[0]); return point(a[1])
def hamilton(half=sp.Rational(1, 2)):                         # 3+1: d(N H)/d pi^ab = 2 N K_ab for general h_ab, pi^ab; the common factor 1/sqrt h is left out
    I = range(3); sy = lambda s: sp.Matrix(3, 3, lambda i, j: sp.Symbol(f'{s}{min(i, j)}{max(i, j)}')); h, p = sy('h'), sy('p'); low = h*p*h; tr = (h*p).trace(); H2 = (low*p).trace() - tr**2/2
    return all(sp.expand(H2.diff(p[a, b])/(1 if a == b else 2) - 2*(low[a, b] - half*h[a, b]*tr)) == 0 for a in I for b in range(a, 3))
def ricci_jet(g, x):                                          # Ricci tensor and Christoffel symbols at the origin from the values of g and its first two derivatives there (fast)
    n = range(len(x)); o = dict.fromkeys(x, 0); ev = lambda M: M.subs(o); gi = ev(g).inv(); d = [ev(g.diff(u)) for u in x]; dd = [[ev(g.diff(u, v)) for v in x] for u in x]; dgi = [-gi*m*gi for m in d]
    L = lambda e, a, b: (d[b][e, a] + d[a][e, b] - d[e][a, b])/2; G = [[[sum(gi[c, e]*L(e, a, b) for e in n) for b in n] for a in n] for c in n]
    dG = lambda k, c, a, b: sum(dgi[k][c, e]*L(e, a, b) + gi[c, e]*(dd[k][b][e, a] + dd[k][a][e, b] - dd[k][e][a, b])/2 for e in n)
    return sp.Matrix(len(x), len(x), lambda a, b: sum(dG(c, c, a, b) - dG(b, c, a, c) + sum(G[c][c][e]*G[e][a][b] - G[c][b][e]*G[e][a][c] for e in n) for c in n)), G
def second_half(seed, quarter=sp.Rational(1, 4)):             # 3+1, any metric: d pi^ab/dt = right-hand side + N sqrt h G^ab (tangential part), random 2-jet of N, N^a, h_ab; everything divided by sqrt h
    random.seed(seed); z = sp.Symbol('y3'); x = (*X, z); y = x[1:]; I = range(3); o = dict.fromkeys(x, 0); mon = [*x, *[a*b for i, a in enumerate(x) for b in x[i:]]]; P = lambda c0: c0 + sum(Q(1)*m for m in mon)
    N, U = P(sp.Rational(3, 2)), sp.Matrix([P(Q(1)) for _ in I]); q = [P(sp.Rational(1, m)) for m in (3, 4, 5)]; h = sp.Matrix([[P(2), q[0], q[1]], [q[0], P(sp.Rational(5, 3)), q[2]], [q[1], q[2], P(3)]])
    ev = lambda M: sp.Matrix(M).subs(o); h0 = ev(h); hi = h0.inv(); N0 = N.subs(o); U0 = ev(U); dU = sp.Matrix(3, 3, lambda c, a: U[c].diff(y[a]).subs(o))                                        # dU[c, a] = d_a N^c
    lie = sp.Matrix(3, 3, lambda a, b: sum(U[c]*h[a, b].diff(y[c]) + h[c, b]*U[c].diff(y[a]) + h[a, c]*U[c].diff(y[b]) for c in I)); W = h.diff(t) - lie; K = ev(W)/(2*N0); k = (hi*K).trace(); up = hi*K*hi; p = up - hi*k
    def dp(u):                                                # derivative of p^ab = K^ab - h^ab K
        dK = (ev(W.diff(u)) - 2*N.diff(u).subs(o)*K)/(2*N0); di = -hi*ev(h.diff(u))*hi; return di*K*hi + hi*dK*hi + hi*K*di - di*k - hi*((di*K).trace() + (hi*dK).trace())
    vol = lambda u: (hi*ev(h.diff(u))).trace()/2              # d ln sqrt h
    pdot = dp(t) + vol(t)*p; Dp = [dp(u) + vol(u)*p for u in y]; lieP = sum((U0[c]*Dp[c] for c in I), sp.zeros(3, 3)) + dU.trace()*p - dU*p - p*dU.T
    R3, G3 = ricci_jet(h.subs(t, 0), y); Ru = hi*R3*hi; R = (hi*R3).trace(); DN = sp.Matrix(3, 3, lambda a, b: N.diff(y[a], y[b]).subs(o) - sum(G3[c][a][b]*N.diff(y[c]).subs(o) for c in I)); low = h0*p*h0; tr = (h0*p).trace()
    rhs = -N0*(Ru - hi*R/2) + hi*DN*hi - hi*(hi*DN).trace() + N0*hi*((low*p).trace()/2 - quarter*tr**2) - 2*N0*(p*h0*p - p*tr/2) + lieP
    L = h*U; g = sp.Matrix(4, 4, lambda i, j: h[i-1, j-1] if i and j else (L[max(i, j)-1] if i or j else -N**2 + (U.T*L)[0])); R4, _ = ricci_jet(g, x); g0 = ev(g); E = R4 - g0*(g0.inv()*R4).trace()/2
    return pdot - rhs == N0*hi*E[1:, 1:]*hi and any(E)
if __name__ == '__main__':
    with Pool(4) as pool: jets, halves = pool.map_async(jet, ((3, 1), (4, 1), (5, 1), (6, -1)), 1), pool.starmap_async(second_half, ((7,), (8,), (9,), (7, sp.Rational(1, 2))), 1); *pts, ctl = jets.get(); *second, sctl = halves.get()                                       # the slow part, side by side
    for i, n in enumerate(('evolution equation of K_ab', 'Hamiltonian constraint = G_NN', 'momentum constraint = G_aN')): res.append(ok(f'{n}: 3 random exact 2-jets,', all(p[i] for p in pts)))
    print('control, sign of K K_ab flipped:', 'rejected, as it must be' if not ctl[0] else 'NOT rejected')
    res.append(ok('spatial Ricci tensor from matter and Lambda', matter())); print('control, sign of rho flipped:', 'NOT rejected' if matter(-1) else 'rejected, as it must be')
    res += [ok('Hamilton, first half: dh_ab/dt = 2 N K_ab with K_ab from the momenta', hamilton()), ok('Ricci tensor from jets = Ricci tensor from the metric', all(ricci_jet(m, X)[0] == ricci(m, X)[0] for m in [sp.Matrix([[2 + t + y1**2, y1*y2, t*y1], [y1*y2, 3 + y2**2 + y1, t*t], [t*y1, t*t, -1 + y2 + t*y1]])])), ok('Hamilton, second half: equation for pi^ab = tangential Einstein tensor, 3 random exact 2-jets,', all(second))]
    print('controls, 1/2 replaced by 1/3 and 1/4 by 1/2:', 'NOT rejected' if hamilton(sp.Rational(1, 3)) or sctl else 'rejected, as it must be')
    A, B = f_of_R(); res += [ok('f(R): momenta of h_ab and phi', A), ok('f(R): K_ab from the momenta', B), ok('f(R): Lagrangian from the Ricci tensor, homogeneous and static case', f_of_R_Lagrangian())]; print('control, 1/6 replaced by 1/3:', 'NOT rejected' if f_of_R(sp.Rational(1, 3))[1] else 'rejected, as it must be')
    a, b, c = sp.symbols('K11 K22 K12'); res.append(ok('quadratic form of the constraint', sp.expand(a*a + b*b + 2*c*c - (a + b)**2 - (a - b)**2/2 - 2*c*c + (a + b)**2/2) == 0))
    S = lambda n: sp.Matrix(3, 3, lambda i, j: sp.Symbol(f'{n}{min(i, j)}{max(i, j)}')); N, Rb = sp.symbols('N Rb'); h, k = S('h'), S('k')              # 3+1: general h_ab and k_ab = 2 N K_ab; the common factor sqrt h is left out
    q = lambda M: (h.adjugate()*M*h.adjugate()*M).trace()/h.det()**2 - (h.adjugate()*M).trace()**2/h.det()**2; Lag = N*(q(k/(2*N)) + Rb); zero = lambda e: sp.cancel(sp.together(e)) == 0
    res.append(ok('variation of the lapse: dL/dN = -(K_ab K^ab - K^2 - R)', zero(Lag.diff(N) + q(k/(2*N)) - Rb))); print('control, sign of R flipped:', 'NOT rejected' if zero(Lag.diff(N) + q(k/(2*N)) + Rb) else 'rejected, as it must be')
    tr = lambda M: (h.adjugate()*M).trace()/h.det(); p = k - h*tr(k); sq = lambda M: (h.adjugate()*M*h.adjugate()*M).trace()/h.det()**2                       # k is K_ab here, p is pi_ab / sqrt h
    res.append(ok('K_ab from the momenta', all(zero(e) for e in p - h*tr(p)/2 - k))); res.append(ok('kinetic term in the momenta: K_ab K^ab - K^2 = (pi_ab pi^ab - pi^2/2)/h', zero(q(k) - sq(p) + tr(p)**2/2)))
    print('control, 1/2 replaced by 1:', 'NOT rejected' if zero(q(k) - sq(p) + tr(p)**2) else 'rejected, as it must be')
    res.append(ok('curvature of h_ab written out in the metric', written_out())); print('control, coefficient of v_a v^a changed:', 'NOT rejected' if written_out(1) else 'rejected, as it must be')
    f = sp.Function('f')(y1, y2); f1, f2 = f.diff(y1), f.diff(y2); H = sp.hessian(f, (y1, y2)); W = 1 - f1**2 - f2**2; h = sp.Matrix([[1 - f1**2, -f1*f2], [-f1*f2, 1 - f2**2]]); hi = h.inv(); k2 = (hi*H*hi*H).trace()/W - (hi*H).trace()**2/W
    res.append(ok('hill: K_ab K^ab - K^2 = -2 N^4 det(dd f)', sp.cancel(sp.together(k2 + 2*H.det()/W**2)) == 0))
    y = (y1, y2); G = lambda c_, i, j: sum(hi[c_, d]*(h[d, i].diff(y[j]) + h[d, j].diff(y[i]) - h[i, j].diff(y[d])) for d in (0, 1))/2
    G = [[[sp.cancel(sp.together(G(c_, i, j))) for j in (0, 1)] for i in (0, 1)] for c_ in (0, 1)]; Ric = lambda i, j: sum(G[c_][i][j].diff(y[c_]) - G[c_][i][c_].diff(y[j]) + sum(G[c_][c_][d]*G[d][i][j] - G[c_][j][d]*G[d][i][c_] for d in (0, 1)) for c_ in (0, 1))
    res.append(ok('hill: curvature of h_ab = -2 N^4 det(dd f)', sp.cancel(sp.together(sum(hi[i, j]*Ric(i, j) for i in (0, 1) for j in (0, 1)) + 2*H.det()/W**2)) == 0))
    N, U1, U2, p, q, r = sp.symbols('N U1 U2 p q r'); h = sp.Matrix([[p, q], [q, r]]); U = sp.Matrix([U1, U2]); L = h*U; gtt = -N**2 + (U.T*L)[0]; nu2 = U1**2/h.inv()[0, 0]   # wall y^1 = const, labels moving with it
    res.append(ok('wall: det h_B = -(N^2 - nu^2) det s', sp.cancel(sp.together(gtt*r - L[1]**2 + (N**2 - nu2)*r)) == 0))
    m, z = sp.symbols('m z', positive=True); R = sp.symbols('R', positive=True); n = sp.Symbol('n', positive=True)                                                     # n = sqrt(1 - 2m/R), so m = R(1 - n^2)/2
    res.append(ok('wall integral: 2 * 4 pi R^2 * N * k_S = 16 pi (R - 2m)', sp.expand(8*sp.pi*R**2*n*2*n/R - 16*sp.pi*(R - 2*R*(1 - n**2)/2)) == 0))
    res.append(ok('E(R) G = R(1 - n)', sp.expand(-4*sp.pi*R**2*(2*n/R - 2/R)/(8*sp.pi) - R*(1 - n)) == 0)); res.append(ok('E(R) G -> m', sp.limit((1 - sp.sqrt(1 - 2*m*z))/z, z, 0, '+') == m))
    raise SystemExit(0 if all(res) else 1)
