# Exact check of the remark on the length of the normal, in 2+1 dimensions: g(N,N) = -n^2 with n an arbitrary positive function.
import sympy as sp
t, y1, y2 = X = sp.symbols('t y1 y2', real=True)
f = lambda name, **k: sp.Function(name, real=True, **k)(*X)
z = lambda e: sp.cancel(sp.together(sp.expand(e))) == 0
Z = lambda M: all(z(e) for e in M)
bad = []
def ok(name, b, want=True):
    print(name, 'holds' if b else 'fails'); (b == want) or bad.append(name)
dT, d1, d2 = sp.symbols('dT d1 d2'); d = sp.Matrix([dT, d1, d2]); E = sp.Matrix([[0, 0], [1, 0], [0, 1]])

# 1. Any metric whatsoever. The normal part V of d/dt is fixed by the sheets and the labels; only V = N N^alpha enters the line element.
g = sp.Matrix(3, 3, lambda i, j: f('g%d%d' % (min(i, j), max(i, j))))
h = g[1:, 1:]; U = h.inv()*g[1:, 0]; V = sp.Matrix([1, -U[0], -U[1]]); w = sp.Matrix([d1, d2]) + U*dT
ok('V is orthogonal to the sheet', Z(E.T*g*V))
ok('ds^2 = g(V,V) dt^2 + h (dy + shift dt)^2, any metric', z((d.T*g*d)[0] - (V.T*g*V)[0]*dT**2 - (w.T*h*w)[0]))

# 2. g(V,V) = -(N n)^2, with N, n, the shift and h_ab arbitrary; the normal is V/N.
N, n, U, h = f('N', positive=True), f('n', positive=True), sp.Matrix([f('U1'), f('U2')]), sp.Matrix([[f('h11'), f('h12')], [f('h12'), f('h22')]])
ds2 = sp.expand(-(N*n)**2*dT**2 + ((sp.Matrix([d1, d2]) + U*dT).T*h*(sp.Matrix([d1, d2]) + U*dT))[0])
g = sp.hessian(ds2, list(d))/2; gi = g.inv().applyfunc(sp.cancel)
nu = sp.Matrix([1, -U[0], -U[1]])/N; nl = (g*nu).applyfunc(sp.cancel)
ok('g(N,N) = -n^2', z((nu.T*nl)[0] + n**2))
ok('N_alpha = -N n^2 d_alpha t', Z(nl + sp.Matrix([N*n**2, 0, 0])))
ok('-det g = (N n)^2 det h', z(g.det() + (N*n)**2*h.det()))
G = lambda c, a, b: sum(gi[c, m]*(sp.diff(g[m, a], X[b]) + sp.diff(g[m, b], X[a]) - sp.diff(g[a, b], X[m])) for m in range(3))/2
D = lambda v, a, b: sp.diff(v[b], X[a]) - sum(G(c, a, b)*v[c] for c in range(3))
R = [(1, 1), (1, 2), (2, 1), (2, 2)]; unit = (nl/n).applyfunc(sp.cancel)
ok('E E nabla N = n K_ab', all(z(D(nl, a, b) - n*D(unit, a, b)) for a, b in R))
ok('control: E E nabla N = K_ab', all(z(D(nl, a, b) - D(unit, a, b)) for a, b in R), want=False)
print('ALL AS EXPECTED' if not bad else 'PROBLEM: ' + ', '.join(bad))
raise SystemExit(1 if bad else 0)
