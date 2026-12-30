# Exact checks of the section on closed sheets in chapter 11 and of the figure "closedenergy".
import sympy as sp
res = []; ok = lambda n, b: (print(n, 'holds' if b else 'FAILS'), res.append(bool(b)))[1]; z = lambda e: sp.simplify(sp.expand(e)) == 0
c, th, a, G, t = sp.symbols('chi theta a G t', positive=True); ph = sp.symbols('phi', real=True); x = (c, th, ph); R3 = range(3); s = sp.sin(c)
h = sp.diag(a**2, a**2*s**2, a**2*s**2*sp.sin(th)**2); hi = h.inv()
Ga = [[[sum(hi[k, d]*(h[d, i].diff(x[j]) + h[d, j].diff(x[i]) - h[i, j].diff(x[d])) for d in R3)/2 for j in R3] for i in R3] for k in R3]
ric = lambda i, j: sum(Ga[k][i][j].diff(x[k]) - Ga[k][i][k].diff(x[j]) + sum(Ga[k][k][d]*Ga[d][i][j] - Ga[k][j][d]*Ga[d][i][k] for d in R3) for k in R3)
Rb = sp.simplify(sum(hi[i, i]*ric(i, i) for i in R3)); ok('three-sphere: Rbar = 6/a^2', z(Rb - 6/a**2))
rho = Rb/(16*sp.pi*G); ok('at rest: rho = 3/(8 pi G a^2)', z(rho - 3/(8*sp.pi*G*a**2)))
area = 4*sp.pi*a**2*s**2; root = a**3*s**2                                          # sqrt(h) without sin(theta), for 0 < chi < pi
k = sp.simplify((root/a).diff(c)/root); R = sp.symbols('R', positive=True); k0 = ((R**2).diff(R)/R**2).subs(R, a*s); ok('edge: k_S = 2 cot(chi)/a, flat 2/(a sin chi)', z(k - 2*sp.cot(c)/a) and z(k0 - 2/(a*s)))
E = sp.simplify(-area*(k - k0)/(8*sp.pi*G)); ok('E = a sin(chi)(1 - cos(chi))/G', z(E - a*s*(1 - sp.cos(c))/G))
u = sp.symbols('u', positive=True); M = sp.integrate(sp.expand(4*sp.pi*rho*a**3*(1 - sp.cos(2*u))/2), (u, 0, c)); ok('matter = 3a(chi - sin cos)/(4G), whole sphere 3 pi a/(4G)', z(M - 3*a*(c - s*sp.cos(c))/(4*G)) and z(M.subs(c, sp.pi) - 3*sp.pi*a/(4*G)))
lead = lambda e: sp.series(e, c, 0, 4).removeO(); ok('small ball: both are a chi^3/(2G)', z(lead(E) - a*c**3/(2*G)) and z(lead(M) - a*c**3/(2*G)))
Ec = a*s*(1 - sp.cos(c))/G; dE = sp.diff(Ec, c); ok('no edge: E(pi) = 0; dE = -a(2 cos + 1)(cos - 1)/G, so the maximum is at 120 degrees, 3 sqrt(3) a/(4G)', Ec.subs(c, sp.pi) == 0 and z(dE + a*(2*sp.cos(c) + 1)*(sp.cos(c) - 1)/G) and z(Ec.subs(c, 2*sp.pi/3) - 3*sp.sqrt(3)*a/(4*G)))
print('control, k_S^0 left out:', 'NOT rejected' if z(-area*k/(8*sp.pi*G) - Ec) else 'rejected, as it must be')
# closed universe: L from sqrt(h) N (Rbar + K_ab K^ab - K^2)/(16 pi G) - sqrt(h) N rho, K_ab = h_ab a'/(N a)
A, N = (sp.Function(n, positive=True)(t) for n in 'AN'); n_, q, r, b = sp.symbols('N q rho b', positive=True); V = 2*sp.pi**2; ok('volume of the unit three-sphere is 2 pi^2', z(sp.integrate(4*sp.pi*(1 - sp.cos(2*u))/2, (u, 0, sp.pi)) - V))
H = q/(n_*b); L = V*b**3*n_*(6/b**2 + 3*H**2 - (3*H)**2)/(16*sp.pi*G) - V*n_*b**3*r; ok('closed universe: the Lagrangian', z(L - (3*sp.pi/(4*G)*(-b*q**2/n_ + n_*b) - 2*sp.pi**2*n_*b**3*r)))
C = L.diff(n_).subs(n_, 1); ok('closed universe: dL/dN = 0 is a\'^2 + 1 = 8 pi G rho a^2/3', z(C - 3*sp.pi*b/(4*G)*(q**2 + 1 - 8*sp.pi*G*r*b**2/3)))
ok('closed universe: canonical energy p a\' - L = -N dL/dN, zero on solutions', z(q*L.diff(q) - L + n_*L.diff(n_)) and z((q*L.diff(q) - L).subs(n_, 1) - (-3*sp.pi/(4*G)*(b*q**2 + b) + 2*sp.pi**2*b**3*r)))
print('ALL HOLD' if all(res) else 'SOME FAILED'); raise SystemExit(0 if all(res) else 1)
