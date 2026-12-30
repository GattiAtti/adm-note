# Exact check of the statements about time functions (chapters 1 and 3).  2+1 dimensions unless stated.
import sympy as sp
res = []
z = lambda M: all(sp.cancel(sp.together(sp.expand(e))) == 0 for e in (M if isinstance(M, sp.MatrixBase) else [M]))
def ok(name, v): print(name, 'holds' if v else 'FAILS'); res.append(bool(v))
T, X, Y, a, v = sp.symbols('T X Y a v', real=True); x = (T, X, Y); eta = sp.diag(-1, 1, 1)
grad = lambda t: sp.Matrix([sp.diff(t, c) for c in x]); norm = lambda t: (grad(t).T*eta*grad(t))[0]

# 1. The lapse from the time function, for any metric: the sheets are t = const in adapted coordinates, and t' = f(t) with F = f'.
N, F = sp.symbols('N F', positive=True); U = sp.Matrix(sp.symbols('U1 U2', real=True)); p, q, r = sp.symbols('p q r', real=True); h = sp.Matrix([[p, q], [q, r]]); L = h*U
g = sp.Matrix(3, 3, lambda i, j: h[i-1, j-1] if i and j else (L[max(i, j)-1] if i or j else -N**2 + (U.T*L)[0])); gi = g.inv(); dt = sp.Matrix([1, 0, 0])
ok('g^{ab} d_a t d_b t = -1/N^2, so N = 1/sqrt(-g^{ab} d_a t d_b t)', z((dt.T*gi*dt)[0] + 1/N**2))
ok("t' = f(t): the same formula gives N/f'", z(((F*dt).T*gi*(F*dt))[0] + (F/N)**2))
n = -N*gi*dt; W = sp.Matrix([1, *sp.symbols('W1 W2', real=True)])
ok('every vector W with W^a d_a t = 1 is N N^a plus a vector in the sheet', z((dt.T*(W - N*n))[0]) and z((dt.T*W)[0] - 1))

# 2. t grows along every future causal curve, 3+1 dimensions, orthonormal frame: d_a t = (p0, P) with p0 > |P|, u = (u0, V) with u0 >= |V|.
P, V = sp.Matrix(sp.symbols('P1:4', real=True)), sp.Matrix(sp.symbols('V1:4', real=True)); C = P.cross(V)
ok('|P|^2 |V|^2 - (P.V)^2 = |P x V|^2 >= 0, hence u^a d_a t = u0 p0 + P.V >= u0 p0 - |V||P| > 0', z(P.dot(P)*V.dot(V) - P.dot(V)**2 - C.dot(C)))
p0, q0 = sp.symbols('p0 q0'); e4 = sp.diag(-1, 1, 1, 1); A, B = sp.Matrix([p0, *P]), sp.Matrix([q0, *V]); s = lambda a, b: (a.T*e4*b)[0]
ok('norm of a sum: both squares and the cross term -2(p0 q0 - P.Q) are negative by the same inequality', z(s(A+B, A+B) - s(A, A) - s(B, B) + 2*(p0*q0 - P.dot(V))))

# 3. The planes t = T - a X and an observer of speed v.
t1 = T - a*X; ok('t = T - aX: g^{ab} d_a t d_b t = -1 + a^2', z(norm(t1) + 1 - a**2)); ok('along X = vT: dt/dT = 1 - av', z(sp.diff(t1.subs(X, v*T), T) - 1 + a*v))
ok('a = 5/4, v = 9/10: t decreases', (1 - a*v).subs({a: sp.Rational(5, 4), v: sp.Rational(9, 10)}) < 0)

# 4. The bowls t = T - sqrt(1 + X^2 + Y^2) + 1: a time function on all of flat space-time, but the light ray X = T stays below t = 1.
R = sp.sqrt(1 + X**2 + Y**2); t2 = T - R + 1
ok('bowls: g^{ab} d_a t d_b t = -1/(1 + r^2) < 0', sp.simplify(norm(t2) + 1/(1 + X**2 + Y**2)) == 0); ok('bowls: lapse sqrt(1 + r^2)', sp.simplify(-norm(t2)*R**2 - 1) == 0)
ray = t2.subs({X: T, Y: 0}); ok('ray X = T: (1 - t)(sqrt(1+T^2) + T) = 1, so t < 1 for ever', sp.expand((1 - ray)*(sp.sqrt(1 + T**2) + T)) == 1); ok('ray: t -> 1', sp.limit(ray, T, sp.oo) == 1)

# 5. The hyperboloids t = sqrt(T^2 - X^2 - Y^2).
t3 = sp.sqrt(T**2 - X**2 - Y**2); ok('hyperboloids inside the light cone: norm -1, lapse 1', sp.simplify(norm(t3) + 1) == 0)
print('ALL HOLD' if all(res) else 'PROBLEM'); raise SystemExit(0 if all(res) else 1)
