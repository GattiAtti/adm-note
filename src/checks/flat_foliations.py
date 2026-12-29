# Foliations of flat 3d space: lapse, shift, h_ab, K_ab from the embedding X^A(t,y), compared with the values printed on the page.
import sympy as sp
t, a, b = sp.symbols('t a b', real=True); T = sp.symbols('t', positive=True); r = sp.symbols('y1', positive=True); O = sp.symbols('Omega', positive=True)
f = sp.Function('f', real=True)(a, b); fa, fb = f.diff(a), f.diff(b); W = 1 - fa**2 - fb**2
c, s, ch, sh = sp.cos, sp.sin, sp.cosh, sp.sinh; ht = sp.symbols('theta', positive=True); M = sp.Matrix; o = sp.zeros(2)
# name: (t, y1, y2), embedding (T, X, Y), signature of the first direction, N, N^a, h_ab, K_ab
FOL = {
'planes':       ((t, a, b), M([t, a, b]), -1, 1, M([0, 0]), sp.eye(2), o),
'rotating':     ((t, a, b), M([t, a*c(O*t) - b*s(O*t), a*s(O*t) + b*c(O*t)]), -1, 1, M([-O*b, O*a]), sp.eye(2), o),
'wedge':        ((t, r, b), M([r*sh(t), r*ch(t), b]), -1, r, M([0, 0]), sp.eye(2), o),
'hyperboloids': ((T, r, b), M([T*ch(r), T*sh(r)*c(b), T*sh(r)*s(b)]), -1, 1, M([0, 0]), T**2*sp.diag(1, sh(r)**2), T*sp.diag(1, sh(r)**2)),
'curved':       ((t, a, b), M([t + f, a, b]), -1, 1/sp.sqrt(W), M([-fa, -fb])/W, M([[1 - fa**2, -fa*fb], [-fa*fb, 1 - fb**2]]), sp.hessian(f, (a, b))/sp.sqrt(W)),
'cylinders':    ((T, b, a), M([a, T*c(b), T*s(b)]), 1, 1, M([0, 0]), sp.diag(T**2, 1), sp.diag(T, 0)),
'spheres':      ((T, ht, b), M([T*c(ht), T*s(ht)*c(b), T*s(ht)*s(b)]), 1, 1, M([0, 0]), T**2*sp.diag(1, s(ht)**2), T*sp.diag(1, s(ht)**2)),
}
def zero(e): return all(sp.simplify(sp.expand(x.rewrite(sp.exp) if x.has(sh, ch) else x)) == 0 for x in M([e]))
def run():
    for name, (x, X, sg, N, U, h, K) in FOL.items():
        eta = sp.diag(sg, 1, 1); y = x[1:]; Dt = X.diff(x[0]); E = X.jacobian(y); J = Dt.row_join(E); g = J.T*eta*J
        dt = (J.inv()[0, :]).T.applyfunc(sp.simplify); nl = sg*N*dt; nu = eta*nl          # N_A = -N d_A t (time), +N d_A t (Euclidean)
        hi = h.inv(); L = h*U; G = lambda c_, i, j: sum(hi[c_, d]*(h[d, i].diff(y[j]) + h[d, j].diff(y[i]) - h[i, j].diff(y[d]))/2 for d in (0, 1))
        cd = M(2, 2, lambda i, j: L[j].diff(y[i]) - sum(G(c_, i, j)*L[c_] for c_ in (0, 1)))
        K1 = M(2, 2, lambda i, j: -(nl.T*E[:, j].diff(y[i]))[0])                           # E E dN = -N_A d_a E_b^A
        K2 = (h.diff(x[0]) - cd - cd.T)/(2*N)                                              # (21.26)
        R = dict(normal=zero((nl.T*nu)[0] - sg) and zero(nl.T*E), eq16=zero(Dt - N*nu - E*U), h=zero(E.T*eta*E - h), gtt=zero(g[0, 0] - sg*N**2 - (U.T*L)[0]),
                 gat=zero(g[1:, 0] - L), vol=zero(g.det() - sg*N**2*h.det()), K_embedding=zero(K1 - K), K_ADM=zero(K2 - K))
        print(name, R); assert all(R.values())
    x, X, sg, N, U, h, K = FOL['hyperboloids']; print('control, K -> -K rejected:', not zero(h.diff(x[0])/2 + K))
def euclid():                                              # signs for a Euclidean normal, general N, N^a, h_ab
    x = sp.symbols('t a b', real=True); F = lambda n: sp.Function(n, real=True)(*x); N, U, h = F('N'), M([F('U1'), F('U2')]), M([[F('p'), F('q')], [F('q'), F('r')]]); L = h*U
    g = sp.Matrix(3, 3, lambda i, j: h[i-1, j-1] if i and j else (L[max(i, j)-1] if i or j else N**2 + (U.T*L)[0])); hi = h.inv(); gi = sp.zeros(3); gi[0, 0] = 1/N**2
    for i in (0, 1):
        gi[0, i+1] = gi[i+1, 0] = -U[i]/N**2
        for j in (0, 1): gi[i+1, j+1] = hi[i, j] + U[i]*U[j]/N**2
    z = lambda e: sp.cancel(sp.together(sp.expand(e))) == 0; low = lambda m, y, c_, i, j: (m[c_, i].diff(y[j]) + m[c_, j].diff(y[i]) - m[i, j].diff(y[c_]))/2
    G = lambda i, j: sum(gi[0, m]*low(g, x, m, i, j) for m in range(3)); y = x[1:]
    D = lambda i, j: L[j].diff(y[i]) - sum(hi[c_, d]*low(h, y, d, i, j)*L[c_] for c_ in (0, 1) for d in (0, 1))
    r = [all(z(e) for e in g*gi - sp.eye(3)), z(g.det() - N**2*h.det()), all(z(-N*G(i+1, j+1) - (h[i, j].diff(x[0]) - D(i, j) - D(j, i))/(2*N)) for i in (0, 1) for j in (0, 1))]
    print('Euclidean signs (inverse metric, volume, K = -N Gamma^t = (21.26)):', r); assert all(r)
if __name__ == '__main__': run(); euclid()
