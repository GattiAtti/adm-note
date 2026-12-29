# Exact check of Blau (21.18)-(21.38) in 2+1 dimensions: lapse, shift and h_ab are arbitrary functions of (t,y1,y2).
import sympy as sp
t, y1, y2 = X = sp.symbols('t y1 y2', real=True)
f = lambda n: sp.Function(n, real=True)(*X)
N, U, h11, h12, h22 = f('N'), sp.Matrix([f('U1'), f('U2')]), f('h11'), f('h12'), f('h22')
h = sp.Matrix([[h11, h12], [h12, h22]]); hi = h.inv(); L = h*U
g = sp.zeros(3)                                   # read off from the line element (21.18)
dT, d1, d2 = dX = sp.symbols('dT d1 d2'); w = sp.Matrix([d1, d2]) + U*dT
ds2 = sp.expand(-N**2*dT**2 + (w.T*h*w)[0])
for i in range(3):
    for j in range(3): g[i, j] = sp.diff(ds2, dX[i], dX[j])/2
z = lambda e: sp.cancel(sp.together(sp.expand(e))) == 0
Z = lambda M: all(z(e) for e in M)
ok = lambda n, b: print(n, 'holds' if b else 'FAILS')
ok('(21.20)', z(g[0, 0] - (-N**2 + (U.T*h*U)[0])) and Z(g[1:, 0] - L) and Z(g[1:, 1:] - h))
gi = sp.zeros(3); gi[0, 0] = -1/N**2
for a in range(2):
    gi[0, a+1] = gi[a+1, 0] = U[a]/N**2
    for b in range(2): gi[a+1, b+1] = hi[a, b] - U[a]*U[b]/N**2
ok('(21.21)', Z(g*gi - sp.eye(3)))
nl = sp.Matrix([-N, 0, 0]); nu = gi*nl            # (21.22), (21.23)
ok('(21.22) norm -1, N^t = 1/N, N^a = -shift/N', z((nl.T*nu)[0] + 1) and z(nu[0] - 1/N) and all(z(nu[a+1] + U[a]/N) for a in (0, 1)))
ok('(21.16)', Z(N*nu + sp.Matrix([0, U[0], U[1]]) - sp.Matrix([1, 0, 0])))
ok('g^{-1} = -N N + h^{ab} E_a E_b', Z(gi + nu*nu.T - sp.diag(0, hi)))
ok('(21.25) squared: -det g = N^2 det h', z(-g.det() - N**2*h.det()))
low = lambda m, x, c, a, b: (sp.diff(m[c, a], x[b]) + sp.diff(m[c, b], x[a]) - sp.diff(m[a, b], x[c]))/2
G = lambda c, a, b: low(g, X, c, a, b)
Y = X[1:]; Gb = lambda c, a, b: low(h, Y, c, a, b)
R = [(a, b) for a in (0, 1) for b in (0, 1)]
K = {(a, b): sum(N*gi[0, m]*G(m, a+1, b+1) for m in range(3)) for a, b in R}     # (21.30), with (21.24)
def dn(a, b): return sp.diff(nl[b], X[a]) - sum(gi[c, m]*G(m, a, b)*nl[c] for c in range(3) for m in range(3))
ok('(21.29) = (21.30)', all(z(dn(a+1, b+1) - K[a, b]) for a, b in R))
ok('(21.31)', all(z(K[a, b] + G(0, a+1, b+1)/N - sum(U[c]*G(c+1, a+1, b+1) for c in (0, 1))/N) for a, b in R))
ok('(21.32)', all(z(2*G(0, a+1, b+1) - sp.diff(L[b], Y[a]) - sp.diff(L[a], Y[b]) + sp.diff(h[a, b], t)) and all(z(G(c+1, a+1, b+1) - Gb(c, a, b)) for c in (0, 1)) for a, b in R))
Lh = {(a, b): sum(U[c]*sp.diff(h[a, b], Y[c]) + h[c, b]*sp.diff(U[c], Y[a]) + h[a, c]*sp.diff(U[c], Y[b]) for c in (0, 1)) for a, b in R}
DL = lambda a, b: sp.diff(L[b], Y[a]) - sum(hi[c, d]*Gb(d, a, b)*L[c] for c in (0, 1) for d in (0, 1))
ok('(21.28)', all(z(Lh[a, b] - DL(a, b) - DL(b, a)) for a, b in R))
ok('(21.26) = (21.38)', all(z(sp.diff(h[a, b], t) - 2*N*K[a, b] - Lh[a, b]) for a, b in R))
print('control, shift sign flipped in (21.26):', 'holds' if all(z(sp.diff(h[a, b], t) - 2*N*K[a, b] + Lh[a, b]) for a, b in R) else 'fails, as it must')
# Intermediate steps shown on the page (steps.py)
Dt = sp.Matrix([1, 0, 0]); sv = sp.Matrix([0, U[0], U[1]]); dtl, svl = g*Dt, g*sv       # d/dt and shift, index lowered
def cd(w, a, b): return sp.diff(w[b], X[a]) - sum(gi[c, m]*G(m, a, b)*w[c] for c in range(3) for m in range(3))
ok('step (21.16): N = -N_alpha (d_t)^alpha, h_ab N^b = g(E_a, d_t)', z((nl.T*Dt)[0] + N) and Z(g[1:, 0] - h*U))
row = g[0, :] - U[0]*g[1, :] - U[1]*g[2, :]
ok('step (21.25): row reduction gives (-N^2, 0, 0)', Z(row - sp.Matrix([[-N**2, 0, 0]])))
ok('step (21.30): nabla_a d_b t = -Gamma^t_ab', all(z(cd(sp.Matrix([1, 0, 0]), a+1, b+1) + sum(gi[0, m]*G(m, a+1, b+1) for m in range(3))) for a, b in R))
ok('(21.35)', all(z(sp.diff(h[a, b], t) - cd(dtl, a+1, b+1) - cd(dtl, b+1, a+1)) for a, b in R))
ok('(21.36), (21.37)', Z(dtl - N*nl - svl))
ok('step (21.38): E E nabla(N N_beta) = N K_ab', all(z(cd(N*nl, a+1, b+1) - N*K[a, b]) for a, b in R))
ok('step (21.38): E E nabla(shift) = bar-nabla_a N_b', all(z(cd(svl, a+1, b+1) - DL(a, b)) for a, b in R))
