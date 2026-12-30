# Exact check of chapter 5: new coordinates on the same sheets.  2+1 dimensions, everything symbolic; only the Jacobian at one event enters, so this holds for all functions.
# Old labels y = y(t, y').  A = (dy/dy')_t, c = (dy/dt)_{y'}; then (dy'/dt)_y = -A^{-1} c.
import sympy as sp
N, F = sp.symbols('N F', positive=True); U = sp.Matrix(sp.symbols('U1 U2')); p, q, r = sp.symbols('p q r'); h = sp.Matrix([[p, q], [q, r]]); A = sp.Matrix(2, 2, sp.symbols('a11 a12 a21 a22')); c = sp.Matrix(sp.symbols('c1 c2'))
def adm(N, U, h): L = h*U; return sp.Matrix(3, 3, lambda i, j: h[i-1, j-1] if i and j else (L[max(i, j)-1] if i or j else -N**2 + (U.T*L)[0]))
z = lambda M: all(sp.cancel(sp.together(e)) == 0 for e in sp.Matrix(M)); res = []
def ok(n, v): print(n, 'holds' if v else 'FAILS'); res.append(bool(v))
g = adm(N, U, h); J = sp.Matrix([[1, 0, 0], [c[0], A[0, 0], A[0, 1]], [c[1], A[1, 0], A[1, 1]]]); new = A.inv()*(U + c)
ok("same t, new labels: N' = N, h' = A^T h A, N'^a = (dy'^a/dy^b) N^b - (dy'^a/dt)_y", z(J.T*g*J - adm(N, new, A.T*h*A)) and z(new - A.inv()*U + (-A.inv()*c)))
print('control, sign of the last term flipped:', 'NOT rejected' if z(J.T*g*J - adm(N, A.inv()*(U - c), A.T*h*A)) else 'rejected, as it must be')
S = sp.diag(1/F, 1, 1); ok("t' = f(t), F = f': N' = N/F, N'^a = N^a/F, h' = h, so N dt does not change", z(S.T*g*S - adm(N/F, U/F, h)))
n = sp.Matrix([1, -U[0], -U[1]])/N; n2 = sp.Matrix([1, -new[0], -new[1]])/N; ok('the normal is the same vector in both coordinate systems', z(J*n2 - n))
E1 = J[:, 1:]; ok("each new E'_a is a combination of the old E_a: same tangent plane, other basis", z(E1[0, :]) and z(E1 - sp.Matrix([[0, 0], [1, 0], [0, 1]])*A))
ok("d_t at fixed y' = d_t at fixed y + (dy^a/dt)_{y'} E_a", z(J[:, 0] - sp.Matrix([1, 0, 0]) - sp.Matrix([[0, 0], [1, 0], [0, 1]])*c))
t, W, x1, x2 = sp.symbols('t Omega X Y', real=True); R = sp.Matrix([[sp.cos(W*t), sp.sin(W*t)], [-sp.sin(W*t), sp.cos(W*t)]]); y = R*sp.Matrix([x1, x2]); ok('rotating labels: -(dy/dt)_X = Omega (-y^2, y^1)', all(sp.simplify(e) == 0 for e in -y.diff(t) - W*sp.Matrix([-y[1], y[0]])))
b1, b2 = sp.symbols('b1 b2'); ok('labels carried along the normals (c = -N^a) have no shift', z(new.subs(dict(zip(c, -U)))))
J2 = sp.Matrix([[1/F, 0, 0], [c[0]/F, A[0, 0], A[0, 1]], [c[1]/F, A[1, 0], A[1, 1]]])
ok("t' = f(t) and y' = y'(t, y) together: N' = N/F, N'^a = (1/F)[(dy'^a/dy^b) N^b - (dy'^a/dt)_y]", z(J2.T*g*J2 - adm(N/F, (A.inv()*U - (-A.inv()*c))/F, A.T*h*A)))
# Foliation-preserving changes: B = d(t', y')/d(t, y) has zeros in the corner dt'/dy.
def block(n): f, *e = sp.symbols('f%d ' % n + ' '.join('a%d_%d' % (n, i) for i in range(6))); return sp.Matrix([[f, 0, 0], [e[0], e[1], e[2]], [e[3], e[4], e[5]]])
B1, B2 = block(1), block(2); corner = lambda M: z(M[0, 1:])
ok('product and inverse keep the zeros, det = f\' det(dy\'/dy)', corner(B1*B2) and corner(B1.inv()) and z(sp.Matrix([B1.det() - B1[0, 0]*B1[1:, 1:].det()])))
e1, e2 = sp.symbols('e1 e2'); C = sp.Matrix([[1, e1, e2], [0, 1, 0], [0, 0, 1]]); ok("with t' depending on y, dt' is not proportional to dt unless dt'/dy = 0", not z((sp.Matrix([[1, 0, 0]])*C)[0, 1:]) and sp.solve(list((sp.Matrix([[1, 0, 0]])*C)[0, 1:]), [e1, e2]) == {e1: 0, e2: 0})
w = sp.symbols('w', real=True); boost = sp.Matrix([[1, -w], [-w, 1]])/sp.sqrt(1 - w**2); ok('a boost has dT\'/dX = -v/sqrt(1-v^2), a drift has none', sp.simplify(boost[0, 1] + w/sp.sqrt(1 - w**2)) == 0 and sp.Matrix([[1, 0], [-w, 1]])[0, 1] == 0)
fx, fy = sp.symbols('f_x f_y', real=True); q2 = 1 - fx**2 - fy**2; W = sp.Matrix([1 + (fx**2 + fy**2)/q2, fx/q2, fy/q2]); ok('figure: on T = t + f(X, Y) the labels carried along the normals move by dX/dt = grad f/(1 - |grad f|^2)', z(sp.Matrix([[fx, 1, 0], [fy, 0, 1]])*sp.diag(-1, 1, 1)*W))
raise SystemExit(0 if all(res) else 1)
