# Exact checks of the two boundary terms of chapter 11 and of the figure "terms".
import sympy as sp
res = []; ok = lambda n, b: (print(n, 'holds' if b else 'FAILS'), res.append(bool(b)))[1]
z = lambda e: sp.simplify(sp.expand(e)) == 0
def geometry(g, x):                                           # inverse metric, Christoffel symbols, Ricci scalar
    n = len(x); R = range(n); gi = g.inv().applyfunc(sp.simplify); G = [[[sp.simplify(sum(gi[c, d]*(g[d, a].diff(x[b]) + g[d, b].diff(x[a]) - g[a, b].diff(x[d])) for d in R)/2) for b in R] for a in R] for c in R]
    ric = lambda a, b: sum(G[c][a][b].diff(x[c]) - G[c][a][c].diff(x[b]) + sum(G[c][c][d]*G[d][a][b] - G[c][b][d]*G[d][a][c] for d in R) for c in R)
    return gi, G, lambda: sp.simplify(sum(gi[a, b]*ric(a, b) for a in R for b in R if gi[a, b] != 0))
def cov(v, G, x): return sp.Matrix(len(x), len(x), lambda i, j: v[j].diff(x[i]) + sum(G[j][i][c]*v[c] for c in range(len(x))))     # nabla_i v^j

# on a sheet: any 2+1 metric with lapse, shift and h_ab arbitrary functions of (t, x, y)
X = t, x, y = sp.symbols('t x y', real=True); f = lambda n, **k: sp.Function(n, **k)(*X); N, A, C = (f(n, positive=True) for n in 'NAC'); U, V, B = f('U'), f('V'), f('B')
h = sp.Matrix([[A, B], [B, C]]); S = sp.Matrix([U, V]); L = h*S; g = sp.Matrix(3, 3, lambda i, j: h[i-1, j-1] if i and j else (L[max(i, j)-1] if i or j else -N**2 + (S.T*L)[0]))
n = sp.Matrix([1, -U, -V])/N; low = sp.Matrix([-N, 0, 0]); hi = h.inv(); gi = sp.Matrix(3, 3, lambda i, j: hi[i-1, j-1] - S[i-1]*S[j-1]/N**2 if i and j else (S[max(i, j)-1]/N**2 if i or j else -1/N**2)); R3 = range(3)
G = [[[sum(gi[c, d]*(g[d, a].diff(X[b]) + g[d, b].diff(X[a]) - g[a, b].diff(X[d])) for d in R3)/2 for b in R3] for a in R3] for c in R3]
D = cov(n, G, X); K = D.trace(); acc = (n.T*D).T; ok('inverse metric', (g*gi - sp.eye(3)).applyfunc(sp.simplify) == sp.zeros(3)); ok('N_a a^a = 0 for every metric', z((low.T*acc)[0]))
flux = lambda s, KK: (-2*s*K, +2*s*(low.T*(acc - n*KK))[0])    # eps = -1, n_out = s N:  2 eps div(n_out)  and  -2 eps n_out.(a - N K)
for s, name in ((1, 'Sigma_f'), (-1, 'Sigma_i')): a, b = flux(s, K); ok(f'on {name}: S_GHY = {-2*s:+d} K, S_GC = {2*s:+d} K, sum 0', z(a + 2*s*K) and z(b - 2*s*K) and z(a + b))
a, b = flux(-1, K); print('control, N on Sigma_i not reversed in one term:', 'NOT rejected' if z(flux(1, K)[0] + b) else 'rejected, as it must be')

# an expanding torus, 3+1
Y = t, y1, y2, y3 = sp.symbols('t y1:4', real=True); a = sp.Function('a', positive=True)(t); _, G4, Rs = geometry(sp.diag(-1, a**2, a**2, a**2), Y); q = a.diff(t); KT = 3*q/a
ok('expanding space: sqrt(g) R = 6(a^2 a\'\' + a a\'^2) = -6 a a\'^2 + d(6 a^2 a\')/dt', z(a**3*Rs() - 6*(a**2*a.diff(t, 2) + a*q**2)) and z(6*(a**2*a.diff(t, 2) + a*q**2) + 6*a*q**2 - (6*a**2*q).diff(t)))
ok('expanding space: K = 3 a\'/a, 2 sqrt(h) K = 6 a^2 a\', ADM Lagrangian -6 a a\'^2', z(cov(sp.Matrix([1, 0, 0, 0]), G4, Y).trace() - KT) and z(2*a**3*KT - 6*a**2*q) and z(a**3*(3*(q/a)**2 - KT**2) + 6*a*q**2))

# the figure: ds^2 = -N(chi)^2 dt^2 + t^2 (dchi^2 + sin^2 chi dOmega^2), N(chi) arbitrary; wall chi = const
T, c, th, ph = Z = sp.symbols('t chi theta phi', positive=True); N = sp.Function('N', positive=True)(c); s = sp.sin(c); g4 = sp.diag(-N**2, T**2, T**2*s**2, T**2*s**2*sp.sin(th)**2); _, G4, Rs = geometry(g4, Z)
n = sp.Matrix([1/N, 0, 0, 0]); D = cov(n, G4, Z); K = sp.simplify(D.trace()); acc = (n.T*D).T.applyfunc(sp.simplify); r = sp.Matrix([0, 1/T, 0, 0]); Th = sp.simplify(cov(r, G4, Z).trace()); ra = (r.T*g4*acc)[0]; kS = 2*sp.cot(c)/T
ok('figure: K = 3/(tN), r.a = N\'/(tN), k_S = 2 cot(chi)/t', z(K - 3/(T*N)) and z(ra - N.diff(c)/(T*N)) and z(sp.simplify(Th - ra - kS)))
vol = N*T**3*s**2; hN = T**3*s**2; Lad = N*hN*(6/T**2 + 3/(T*N)**2 - K**2); Jt, Jc = (acc - n*K)[0], (acc - n*K)[1]          # Rbar = 6/t^2 on a three-sphere of radius t
ok('figure: sqrt(g) R = ADM Lagrangian - 2 d_a(sqrt(g) J^a), J = a - N K', z(sp.simplify(vol*Rs() - Lad + 2*(vol*Jt).diff(T) + 2*(vol*Jc).diff(c))))
ok('figure: the flux gives +2 sqrt(h) K on the sheets and -2 sqrt(h_B) r.a on the wall', z(-2*vol*Jt - 2*hN*K) and z(-2*vol*Jc + 2*N*T**2*s**2*ra))
hB = N*T**2*s**2; I = lambda e: sp.integrate(sp.expand(sp.simplify(e)), (T, 1, 2))
ok('figure, readings: 2 sqrt(h) K = 6 t^2 sin^2/N; wall: 6 N sin cos and 3 N\' sin^2 (times 4 pi)', z(2*hN*K - 6*T**2*s**2/N) and z(I(2*hB*kS) - 6*N*s*sp.cos(c)) and z(I(2*hB*ra) - 3*N.diff(c)*s**2))
b = sp.symbols('b', positive=True); ok('figure: N = 1 + b sin^2(chi/2) has N\' = b sin(chi)/2', z(sp.simplify((1 + b*sp.sin(c/2)**2).diff(c) - b*s/2)))
print('ALL HOLD' if all(res) else 'SOME FAILED'); raise SystemExit(0 if all(res) else 1)
