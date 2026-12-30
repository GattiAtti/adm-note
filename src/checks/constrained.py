# Exact checks of chapter 2: Dirac's method for two beads on an unmarked rail, for a ball that carries its own clock, and for a massive vector field; and the formulas behind the three figures.
from sympy import *
bad = []
def ok(s, b): print(('PASS ' if b else 'FAIL ') + s, flush=True); bad.append(s) if not b else None
zero = lambda e: all(simplify(expand(w)) == 0 for w in (e if isinstance(e, MatrixBase) else Matrix([e])))
def pb(f, g, q, p): return sum(diff(f, a)*diff(g, b) - diff(f, b)*diff(g, a) for a, b in zip(q, p))
def dirac(f, g, S, q, p): D = Matrix(len(S), len(S), lambda i, j: pb(S[i], S[j], q, p)).inv(); return simplify(pb(f, g, q, p) - sum(pb(f, S[i], q, p)*D[i, j]*pb(S[j], g, q, p) for i in range(len(S)) for j in range(len(S))))

# 1. two beads: L = (x' - l)^2/2 + (y' - l)^2/2 - (x - y)^2/2
x, y, l, vx, vy, vl, px, py, pl, v = symbols('x y l vx vy vl px py pl v', real=True); q, p = (x, y, l), (px, py, pl)
L = (vx - l)**2/2 + (vy - l)**2/2 - (x - y)**2/2; V = (vx, vy, vl)
ok('beads: the Hessian has rank 2 of 3', hessian(L, V).rank() == 2); sol = solve([px - L.diff(vx), py - L.diff(vy)], [vx, vy])
H = expand((px*vx + py*vy - L).subs(sol)); G = px + py; ok('beads: H_0 = (px^2 + py^2)/2 + (x-y)^2/2 + l (px + py), p_l = 0', zero(H - (px**2 + py**2)/2 - (x - y)**2/2 - l*G) and L.diff(vl) == 0)
HT = H + v*pl; ok('beads: p_l\' = -G, G\' = 0, l\' = v', zero(pb(pl, HT, q, p) + G) and zero(pb(G, HT, q, p)) and pb(l, HT, q, p) == v); ok('beads: first class', pb(pl, G, q, p) == 0)
ok('beads: {.,G} moves x and y alike; x - y and p do not change', [pb(f, G, q, p) for f in (x, y, x - y, px, py)] == [1, 1, 0, 0, 0])
t = symbols('t', real=True); e, X, Y, Lam = (Function(n, real=True)(t) for n in ('e', 'X', 'Y', 'Lam')); LL = lambda X, Y, Lam: (X.diff(t) - Lam)**2/2 + (Y.diff(t) - Lam)**2/2 - (X - Y)**2/2
ok('beads: L is invariant under x, y -> + e, l -> l + e\'', zero(LL(X + e, Y + e, Lam + e.diff(t)) - LL(X, Y, Lam))); ok('beads, control: not without the change of l', not zero(LL(X + e, Y + e, Lam) - LL(X, Y, Lam)))
r0, p0, c, w = symbols('r0 p0 c w', real=True); W = sqrt(2); r = r0*cos(W*t) + W*p0*sin(W*t); P = p0*cos(W*t) - r0/W*sin(W*t); s = 2*c*t + w*sin(2*t); lam = c + w*cos(2*t); xx, yy = (s + r)/2, (s - r)/2
ok('figure beads: solves Hamilton\'s equations with l(t) = c + w cos 2t', zero(xx.diff(t) - P - lam) and zero(yy.diff(t) + P - lam) and zero(P.diff(t) + r)); ok('figure beads: P^2 + r^2/2 is constant', zero((P**2 + r**2/2).diff(t)))

# 2. gauge condition F = x cos a + y sin a
a = symbols('a', real=True); F = x*cos(a) + y*sin(a); q2, p2 = (x, y), (px, py); d = pb(F, G, q2, p2)
ok('{F, G} = cos a + sin a, zero at 135 degrees', zero(d - cos(a) - sin(a)) and d.subs(a, 3*pi/4) == 0); D = lambda f, g: dirac(f, g, [F, G], q2, p2); m = sin(a)/(sin(a) + cos(a))
ok('Dirac brackets: {x, px} = sin a/(sin a + cos a), {x - y, px} = 1, constraints drop out', zero(D(x, px) - m) and zero(D(x - y, px) - 1) and all(zero(D(f, g)) for f in (x, y, px, py) for g in (F, G)))
pp = symbols('P', real=True); lg = pp*(sin(a) - cos(a))/(sin(a) + cos(a)); ok('F\' = 0 fixes l', zero(cos(a)*(pp + lg) + sin(a)*(-pp + lg))); rr = symbols('r', real=True); ss = rr*(sin(a) - cos(a))/(sin(a) + cos(a)); ok('the section F = 0 at given r', zero(cos(a)*(ss + rr)/2 + sin(a)*(ss - rr)/2))

# 3. the ball with a clock: z(tau), t(tau), L = m z'^2/(2 t') - m g z t'
mm, g, N = symbols('m g N', positive=True); z, T, pz, pt, vz = symbols('z T pz pt vz', real=True); vt = symbols('vt', positive=True); L = mm*vz**2/(2*vt) - mm*g*z*vt; Hb = pz**2/(2*mm) + mm*g*z; C = pt + Hb; mom = {pz: L.diff(vz), pt: L.diff(vt)}
ok('clock: Hessian of rank 1, C = p_t + H = 0 identically, H_0 = 0', simplify(hessian(L, (vz, vt))).rank(simplify=True) == 1 and zero(C.subs(mom)) and zero((pz*vz + pt*vt - L).subs(mom)))
Q, R = (z, T), (pz, pt); ok('clock: t\' = N, z\' = N p/m, p\' = -N m g, p_t\' = 0', [simplify(pb(f, N*C, Q, R)) for f in (T, z, pz, pt)] == [N, N*pz/mm, -N*mm*g, 0])
u, b, Tm, z0, q0 = symbols('u b Tm z0 q0', positive=True); tt = Tm*(u + b*u*(1 - u)); zt = z0 + q0*tt/mm - g*tt**2/2; pzt = q0 - mm*g*tt; NN = Tm*(1 + b*(1 - 2*u))
ok('figure clock: N = dt/du, and the curve solves the equations for every b', zero(tt.diff(u) - NN) and zero(zt.diff(u) - NN*pzt/mm) and zero(pzt.diff(u) + NN*mm*g) and zero((pzt**2/(2*mm) + mm*g*zt).diff(u)))
f = Function('f')(u); Z = Function('Z')(u); Tt = Function('Tt')(u); LC = lambda Z, Tt: mm*Z.diff(u)**2/(2*Tt.diff(u)) - mm*g*Z*Tt.diff(u); h = symbols('h'); eps = Function('eps')(u)
var = LC(Z + h*eps*Z.diff(u), Tt + h*eps*Tt.diff(u)).doit().diff(h).subs(h, 0).doit(); ok('clock: a change of the label tau changes L by a total derivative', zero(simplify(var - (eps*LC(Z, Tt)).diff(u).doit())))
# relativistic particle: L = x'^2/(2N) - N m^2/2
k = symbols('k0:3', real=True); sg = (-1, 1, 1); vv = symbols('u0:3', real=True); Lr = sum(s_*w_**2 for s_, w_ in zip(sg, vv))/(2*N) - N*mm**2/2; low = [Lr.diff(w_) for w_ in vv]; Hr = simplify(sum(a_*b_ for a_, b_ in zip(low, vv)) - Lr)
ok('relativistic particle: H_0 = N (p^2 + m^2)/2', zero(Hr - N*(sum(s_*l_**2 for s_, l_ in zip(sg, low)) + mm**2)/2))

# 4. massive vector field, one Fourier mode is enough because everything is linear: H = (P^2 + B^2 + m^2 A^2)/2 - m^2 A0^2/2 - A0 div P
S = symbols('s1:4', real=True); Fn = lambda n: Function(n, real=True)(*S); A0, Ps = Fn('A0'), Matrix([Fn(f'P{i}') for i in (1, 2, 3)]); divP = sum(Ps[i].diff(S[i]) for i in range(3)); HH = -mm**2*A0**2/2 - A0*divP
chi = HH.diff(A0); ok('massive field: dH/dA_0 = div E - m^2 A_0, and it depends on A_0', zero(chi - (-divP - mm**2*A0)) and chi.diff(A0) == -mm**2)

# 4b. gauge condition d^a A_a = 0: A_dot = P + d A_0 gives d^a d_a A_0 = -div P = div E = rho; charge at rest, A_0 = -q/(4 pi r), E_a = d_a A_0 when A_a does not change
Ad = Matrix([Ps[i] + A0.diff(S[i]) for i in range(3)]); ok('gauge condition: div A_dot = 0 is laplace A_0 = div E, E = -P', zero(sum(Ad[i].diff(S[i]) for i in range(3)) - (sum(A0.diff(s_, 2) for s_ in S) + divP)))
rad, qe = symbols('r q', positive=True); Ac = -qe/(4*pi*rad); ok('charge at rest: laplace A_0 = 0 for r > 0, flux of E_a = d_a A_0 is q', zero((rad**2*Ac.diff(rad)).diff(rad)) and zero(4*pi*rad**2*Ac.diff(rad) - qe)); ok('control: with +q/(4 pi r) the flux is not q', not zero(-4*pi*rad**2*Ac.diff(rad) - qe))
# 4c. a secondary first-class constraint that generates no gauge transformation: L = exp(l) q'^2/2
qq, vqq = symbols('qq vqq', real=True); Lc = exp(l)*vqq**2/2; Hc = simplify((px*vqq - Lc).subs(vqq, px*exp(-l))); HcT = Hc + v*pl; Qc, Rc = (qq, l), (px, pl)
ok('conjecture: H_0 = exp(-l) p^2/2, p_l\' = H_0, p\' = 0', zero(Hc - exp(-l)*px**2/2) and zero(pb(pl, HcT, Qc, Rc) - Hc) and pb(px, HcT, Qc, Rc) == 0)
ok('conjecture: {p_l, p} = 0, p shifts q, but q\' = 0 on the surface while l\' = v is free', pb(pl, px, Qc, Rc) == 0 and pb(qq, px, Qc, Rc) == 1 and pb(qq, HcT, Qc, Rc).subs(px, 0) == 0 and pb(l, HcT, Qc, Rc) == v)

# 4d. brackets of smeared constraints with both kinds of pairs; densities depend on fields and first derivatives
P0, al, be, ps = Fn('P0'), Fn('al'), Fn('be'), Fn('ps'); As = Matrix([Fn(f'A{i}') for i in (1, 2, 3)]); fd = lambda K, u: K.diff(u) - sum(K.diff(u.diff(s_)).diff(s_) for s_ in S)
fb = lambda F, K: expand(sum(fd(F, a)*fd(K, b) - fd(F, b)*fd(K, a) for a, b in zip([A0, *As], [P0, *Ps]))); Ga = -ps*divP
ok('{int b P^0, int Psi div E} = 0; with the mass term it is + m^2 b Psi', zero(fb(be*P0, Ga)) and zero(fb(be*P0, ps*chi) - mm**2*be*ps)); ok('P^0\' = -div E from H', zero(-fd(HH.subs(mm, 0), A0) - divP))
Gf = al*P0 + Ga; ok('complete generator: delta A_0 = alpha (= dPsi/dt), delta A_a = d_a Psi, delta E = 0', zero(fd(Gf, P0) - al) and zero(Matrix([fd(Gf, Ps[i]) - ps.diff(S[i]) for i in range(3)])) and zero(Matrix([fd(Gf, u) for u in (A0, *As)])))
wv = Fn('w'); dA0, dA = wv*t, t**2/2*wv; ok('two choices of v: differences w t and t^2/2 d_a w solve A_0\' = w, A_a\' = d_a A_0, Psi = w t^2/2', zero(dA0.diff(t) - wv) and zero(Matrix([dA.diff(s_).diff(t) - dA0.diff(s_) for s_ in S])) and zero(dA.diff(t) - dA0))

# 4e. total Hamiltonian of the Maxwell field: H_T = (P^2 + B^2)/2 - A_0 div P + v P^0, B = curl A
curl = lambda V: Matrix([V[(i+2)%3].diff(S[(i+1)%3]) - V[(i+1)%3].diff(S[(i+2)%3]) for i in range(3)]); Bm = curl(As); vf = Fn('v'); HM = (Ps.dot(Ps) + Bm.dot(Bm))/2 - A0*divP + vf*P0
ok('Maxwell H_T: A_0\' = v, P^0\' = div P = -div E, A_a\' = P_a + d_a A_0, P\' = -curl B', zero(fd(HM, P0) - vf) and zero(-fd(HM, A0) - divP) and zero(Matrix([fd(HM, Ps[i]) - Ps[i] - A0.diff(S[i]) for i in range(3)])) and zero(Matrix([-fd(HM, As[i]) for i in range(3)]) + curl(Bm)))

# 5. counting: twice the number of degrees of freedom = dimension - 2 first class - second class
n = lambda dim, first, second=0: dim - 2*first - second
ok('counting: beads 2, clock 2, Maxwell 4, massive 6, gravity 4', [n(6, 2), n(4, 1), n(8, 2), n(8, 0, 2), n(20, 8)] == [2, 2, 4, 6, 4])
raise SystemExit(1 if bad else 0)
