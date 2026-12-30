# Exact check of the thrown ball in chapter 1: the solution obeys Hamilton's equations and the initial data, and H is conserved.
import sympy as sp
t, m, g = sp.symbols('t m g', positive=True); x0, p0 = sp.Matrix(sp.symbols('x0 y0 z0', real=True)), sp.Matrix(sp.symbols('p1 p2 p3', real=True)); X, P = sp.Matrix(sp.symbols('x y z')), sp.Matrix(sp.symbols('a b c')); e = sp.Matrix([0, 0, 1])
H = P.dot(P)/(2*m) + m*g*X[2]; x, p = x0 + p0*t/m - g*t**2*e/2, p0 - m*g*t*e; on = dict(zip([*X, *P], [*x, *p])); z = lambda M: all(sp.expand(q) == 0 for q in M)
r = [z(x.diff(t) - sp.Matrix([H.diff(q) for q in P]).subs(on)), z(p.diff(t) + sp.Matrix([H.diff(q) for q in X]).subs(on)), x.subs(t, 0) == x0 and p.subs(t, 0) == p0, sp.expand(H.subs(on).diff(t)) == 0]
for n, v in zip(("x' = dH/dp", "p' = -dH/dx", 'initial data', 'H is conserved'), r): print(n, 'holds' if v else 'FAILS')
raise SystemExit(0 if all(r) else 1)
