# Exact checks for smeared constraints: the Gauss law with a weight (chapter 1, figures smear, poke, pushes) and deformations of a sheet in a different order (chapter 11, figure deform).
from sympy import *
bad = []
def ok(s, b): print(('PASS ' if b else 'FAIL ') + s, flush=True); bad.append(s) if not b else None
zero = lambda e: all(simplify(expand(w.doit())) == 0 for w in (e if isinstance(e, MatrixBase) else Matrix([e])))
x, y, z = S = symbols('x y z', real=True); w, s, q, l = symbols('w s q l', positive=True); a, b, p1, p2 = symbols('a b p1 p2', real=True)

# 1. general statements, arbitrary functions on space
F = lambda n: Function(n, real=True)(*S); Psi, Ph = F('Psi'), F('Phi'); E = Matrix([F(f'E{i}') for i in (1, 2, 3)]); grad = lambda f: Matrix([f.diff(c) for c in S]); div = lambda v: sum(v[i].diff(S[i]) for i in range(3))
curl = lambda v: Matrix([v[(i + 2) % 3].diff(S[(i + 1) % 3]) - v[(i + 1) % 3].diff(S[(i + 2) % 3]) for i in range(3)]); var = lambda L, f: L.diff(f) - sum(L.diff(f.diff(c)).diff(c) for c in S)
ok('Psi d_b E^b = -E^b d_b Psi + total derivative', zero(Psi*div(E) + E.dot(grad(Psi)) - div(Psi*E)))
dG = lambda f: Matrix([var(f*div(E), e) for e in E]); ok('dG/dE^a = -d_a Psi, so {A_a, G} = dG/dPi^a = +d_a Psi', zero(dG(Psi) + grad(Psi))); ok('control: not +d_a Psi for dG/dE^a', not zero(dG(Psi) - grad(Psi)))
ok('the change of A does not depend on A or E: a second push finds the same d_a Phi', not any(grad(Ph).has(e) for e in E)); ok('B does not notice: eps d d Psi = 0', zero(curl(grad(Psi))))

# 2. figure smear: E = sum q/(2 pi) (1 - exp(-r^2/s^2)) r_vec/r^2 in the plane, weight exp(-|y - c|^2/w^2)
r2 = x**2 + y**2; e = Matrix([x, y])*q/(2*pi*r2)*(1 - exp(-r2/s**2)); D = q/(pi*s**2)*exp(-r2/s**2); ok('spot: d_b E^b = q/(pi s^2) exp(-r^2/s^2)', zero(e[0].diff(x) + e[1].diff(y) - D))
one = lambda c, p: simplify(integrate(exp(-(x - c)**2/w**2 - (x - p)**2/s**2), (x, -oo, oo))); g = q/(pi*s**2)*one(a, p1)*one(b, p2); d2 = (a - p1)**2 + (b - p2)**2
ok('G[Psi] = q w^2/(s^2 + w^2) exp(-d^2/(s^2 + w^2))', zero(g/(q*w**2/(s**2 + w**2)*exp(-d2/(s**2 + w**2))) - 1)); mean = q/(pi*(s**2 + w**2))*exp(-d2/(s**2 + w**2))
ok('mean value with this weight; it tends to d_b E^b at the centre for w -> 0', zero(g/(pi*w**2)/mean - 1) and zero(mean.subs(w, 0) - q/(pi*s**2)*exp(-d2/s**2)))
c = symbols('c'); v = exp(-r2/c)*Matrix([-y, x]); ok('circles: d_b E^b = 0', zero(v[0].diff(x) + v[1].diff(y)))

# 3. figure poke: a line of field from P to Q has a source at P and a sink at Q
k1, k2 = symbols('k1 k2', real=True); h = lambda X, Y: exp(-(X - p1)**2 - 2*(Y - p2)**2)*(1 + X*Y)
line = h(a + l*k1, b + l*k2) - h(a, b); slope = k1*h(x, y).diff(x) + k2*h(x, y).diff(y)
ok('(Psi(Q) - Psi(P))/l -> k^a d_a Psi', zero(limit(line/l, l, 0) - slope.subs({x: a, y: b}, simultaneous=True)))

# 4. sheets in flat space-time (x, y, t): push by e1 along the normal, then by e2, and the other way round.  Any spacelike sheet, any e1 and e2
eta = diag(1, 1, -1); ip = lambda m, n: (m.T*eta*n)[0]; eps = symbols('eps', real=True); j = symbols('a0:2 b0:2', real=True)
# at one event choose the frame with n = (0, 0, 1), E_1 = (a0, a1, 0), E_2 = (b0, b1, 0); this is no restriction, since a Lorentz transformation reaches it for every spacelike sheet
A1, A2 = Matrix([j[0], j[1], 0]), Matrix([j[2], j[3], 0]); n0 = Matrix([0, 0, 1]); H = Matrix(2, 2, lambda i, k: ip((A1, A2)[i], (A1, A2)[k])); Hi = H.inv(); fe, fu, fv = symbols('e e_u e_v', real=True)
K1, K2 = [Matrix(symbols(f'{q_}0:2', real=True)) for q_ in ('k', 'm')]; nu, nw = [A1*K[0] + A2*K[1] for K in (K1, K2)]                             # derivatives of the normal: tangent to the sheet
t1, t2 = A1 + eps*(fu*n0 + fe*nu), A2 + eps*(fv*n0 + fe*nw); N = eta*t1.cross(t2); N = N/sqrt(-ip(N, N)); dn = N.diff(eps).subs(eps, 0); sg = simplify(N.subs(eps, 0)[2])
dn = simplify(dn/sg); want = sum((Hi[i, k]*(fu, fv)[k]*(A1, A2)[i] for i in (0, 1) for k in (0, 1)), zeros(3, 1)); ok('normal of a pushed sheet: dn = h^ab d_b e E_a', zero(dn - want)); ok('control: dn is not -h^ab d_b e E_a', not zero(dn + want))
E1, E2, u1, v1, u2, v2 = symbols('e1 e2 u1 v1 u2 v2', real=True); first = lambda e_, g_: e_*want.subs({fu: g_[0], fv: g_[1]}, simultaneous=True)
gap = first(E1, (u2, v2)) - first(E2, (u1, v1)); ok('e2 first, minus e1 first: the points move by h^ab (e1 d_b e2 - e2 d_b e1) in the sheet, and not along the normal', zero(gap - sum((Hi[i, k]*(E1*(u2, v2)[k] - E2*(u1, v1)[k])*(A1, A2)[i] for i in (0, 1) for k in (0, 1)), zeros(3, 1))))
# figure deform: lift by c, tilt with e = chi x
ch, L, xi = symbols('chi c xi', real=True); n = lambda k: Matrix([sinh(k), cosh(k)]); tg = lambda k: Matrix([cosh(k), sinh(k)]); g2 = diag(1, -1); i2 = lambda m, k: (m.T*g2*k)[0]; tilt = xi*tg(ch)
ok('tilt: X = xi (cosh chi, sinh chi) moves along its normal with the speed xi', zero(tilt.diff(ch) - xi*n(ch)) and zero(i2(tg(ch), n(ch))) and zero((i2(n(ch), n(ch)) + 1).rewrite(exp)))
A, B = Matrix([0, L]) + tilt, tilt + L*n(ch); d = B - A; sm = lambda e_: simplify(expand(e_.rewrite(exp)))
ok('gap: c sinh(chi) along the sheet, c (1 - cosh(chi)) along the normal', sm(i2(d, tg(ch)) - L*sinh(ch)) == 0 and sm(-i2(d, n(ch)) - L*(1 - cosh(ch))) == 0)
# 5. the algebra of the weights (e, xi^a) on a sheet with the fixed metric h_ab = delta_ab: [1, 2] = (xi1 e2 - xi2 e1, [xi1, xi2] + h^ab (e1 d_b e2 - e2 d_b e1))
dd = lambda v, f_: sum(v[i]*diff(f_, S[i]) for i in range(3))
def wb(m, k, g=1): return (expand(dd(m[1], k[0]) - dd(k[1], m[0])), [expand(dd(m[1], k[1][i]) - dd(k[1], m[1][i]) + g*(m[0]*diff(k[0], S[i]) - k[0]*diff(m[0], S[i]))) for i in range(3)])
def jac(p_, q_, r_, g=1): T = [wb(m, wb(k, n_, g), g) for m, k, n_ in ((p_, q_, r_), (q_, r_, p_), (r_, p_, q_))]; return [simplify(sum(T[i][0] for i in range(3)))] + [simplify(sum(T[i][1][c_] for i in range(3))) for c_ in range(3)]
gen = lambda n_, lapse=1: (lapse*Function('e' + n_)(*S), [Function(f'v{n_}{i}')(*S) for i in range(3)])
ok('shifts alone: Jacobi identity for arbitrary vector fields', not any(jac(gen('a', 0), gen('b', 0), gen('c', 0)))); ok('shifts act on lapses: Jacobi identity for two arbitrary shifts and one arbitrary lapse', not any(jac(gen('a', 0), gen('b', 0), (gen('c')[0], [0, 0, 0]))))
ok('control: arbitrary lapses and shifts with a fixed metric do not obey it', any(jac((x**2, [0]*3), (y, [0]*3), (Integer(1), [0]*3)) + jac((x**2, [0]*3), (Integer(1), [0]*3), (Integer(0), [y, 0, 0]))))
def aff(n_): c_ = symbols(f'{n_}0:10'); return (c_[0] + c_[1]*x + c_[2]*y + c_[3]*z, [c_[4] + c_[8]*z - c_[9]*y, c_[5] + c_[9]*x - c_[7]*z, c_[6] + c_[7]*y - c_[8]*x])
P1, P2, P3 = aff('a'), aff('b'), aff('c'); W = wb(P1, P2); ok('linear lapses and rigid shifts, ten parameters: Jacobi identity', not any(jac(P1, P2, P3)))
ok('and they are closed: the bracket is linear and rigid again', all(expand(diff(W[0], m, k)) == 0 for m in S for k in S) and all(expand(diff(W[1][i], S[k]) + diff(W[1][k], S[i])) == 0 for i in range(3) for k in range(3)))
Z0 = [0]*3; ok('lift and tilt give the translation c chi', wb((L, Z0), (ch*x, Z0)) == (0, [L*ch, 0, 0])); ok('two tilts give a rotation', wb((x, Z0), (y, Z0)) == (0, [-y, x, 0]))
print('ALL HOLD' if not bad else f'{len(bad)} FAILED'); raise SystemExit(bool(bad))
