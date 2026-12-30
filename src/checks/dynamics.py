# Exact checks of the formulas in chapters 9 and 11 that the other files do not cover.  2+1 dimensions unless stated.
import random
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
if __name__ == '__main__':
    pts = [point() for _ in range(3)]
    for i, n in enumerate(('evolution equation of K_ab', 'Hamiltonian constraint = G_NN', 'momentum constraint = G_aN')): res.append(ok(f'{n}: 3 random exact 2-jets,', all(p[i] for p in pts)))
    print('control, sign of K K_ab flipped:', 'rejected, as it must be' if not point(-1)[0] else 'NOT rejected')
    a, b, c = sp.symbols('K11 K22 K12'); res.append(ok('quadratic form of the constraint', sp.expand(a*a + b*b + 2*c*c - (a + b)**2 - (a - b)**2/2 - 2*c*c + (a + b)**2/2) == 0))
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
