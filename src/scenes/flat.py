# Foliations of flat three-dimensional space.  The embeddings, lapses, shifts and curvatures are those checked in ../checks/flat_foliations.py.
import numpy as np, sympy as sp
from checks import flat_foliations as X_
from .adm import Scene, surf, lines, Mesh, NOR, SH, DT_, ED, SL, GR, CON
f3 = lambda v: ('%.3f' % (v + 0.)).replace('-0.000', '0.000')
MEMO = {}
def nume(name, OM=.5, hill=.7):
    k = (name, OM, hill)
    if k not in MEMO: MEMO[k] = nume_(name, sp.nsimplify(OM), sp.nsimplify(hill)*sp.exp(-X_.a**2 - X_.b**2))
    return MEMO[k]
def nume_(name, OM, fexp):                                             # numerical embedding, frame and normal, vectors ordered (X, Y, T)
    x, X, sg, N, U, h, K = X_.FOL[name]; S = lambda e: sp.Matrix([e]).subs(X_.f, fexp).doit().subs(X_.O, OM); P = sp.Matrix([X[1], X[2], X[0]])
    J = P.jacobian(x); n = (J[:, 0] - J[:, 1:]*U)/N; F = lambda e: (lambda g: lambda *z: np.array(g(*z), float))(sp.lambdify(x, S(e), 'numpy'))
    g = sp.lambdify(x, list(S(P)), 'numpy')
    return dict(X=lambda t, u, v: np.stack(np.broadcast_arrays(*[np.asarray(q, float) for q in g(t, u, v)]), -1), J=F(J), n=F(n), N=F(sp.Matrix([N])), U=F(U), h=F(h), K=F(K))
def sheet(s, m, t, u, v, op=.8, col=SL, step=3, lab=None, at=(-1, 3), d=(24, 10)):
    A, B = np.meshgrid(u, v, indexing='ij'); G = m['X'](t, A, B); s.add(surf(G, col, op)); i_ = sorted({*range(0, len(u), step), len(u) - 1}); j_ = sorted({*range(0, len(v), step), len(v) - 1})
    s.add(lines([G[i] for i in i_] + [G[:, j] for j in j_], GR, 2))
    if lab: s.L('S' + lab, G[at], lab, *d)
def carried(s, m, ys, t0, t1, first=False):                 # curves of fixed label
    c = [m['X'](np.linspace(t0, t1, 41), y[0], y[1]) for y in ys]; s.add(lines(c, '#E9A58E', 5)); s.dots(np.array([q[i] for q in c for i in (0, -1)]), '#A06A55', 4)
def frame(s, m, t, y, k=1., e=(.6, .6), cone=.5, la={}):
    p = m['X'](t, *y); J, n, N, U = m['J'](t, *y), m['n'](t, *y).ravel(), float(m['N'](t, *y).ravel()[0]), m['U'](t, *y).ravel(); sh = J[:, 1:]@U
    assert np.allclose(J[:, 0], N*n + sh); big = np.linalg.norm(sh) > 1e-9
    if cone: s.cone(p, cone)
    s.dots(p); s.arrow(p, k*N*n, NOR, .028); D = dict(n=(-38, 0), t=(36, 0), b=(0, -20), E1=(14, 14), E2=(14, -12)); D.update(la)
    if big: s.arrow(p, k*J[:, 0], DT_); s.arrow(p + k*N*n, k*sh, SH, .024); s.L('t', p + k*J[:, 0], r'\ct{(\partial_t)^\alpha}', *D['t']); s.L('b', p + k*N*n + k*sh/2, r'\cs{E_a^\alpha N^a}', *D['b'])
    s.L('n', p + k*N*n, r'\cn{N\,N^\alpha}' if big else r'\cn{N\,N^\alpha}=\ct{(\partial_t)^\alpha}', *D['n'])
    for i in (0, 1):
        E = J[:, i + 1]; E = E/np.linalg.norm(E)*e[i]; s.arrow(p, E, ED, .022); s.L(f'E{i}', p + E, r'\ce{E_%d^\alpha}' % (i + 1), *D[f'E{i+1}'])
def rd(s, m, t, y, names, h=True, K=True):                   # numbers at the marked point
    N, U = float(m['N'](t, *y).ravel()[0]), m['U'](t, *y).ravel(); s.num.append([r'\cn{N}', f3(N)])
    if abs(U).max() > 1e-12 or names is None: s.num += [[r'\cs{N^1}', f3(U[0])], [r'\cs{N^2}', f3(U[1])]]
    a, b = names or ('1', '2'); H, k = m['h'](t, *y), m['K'](t, *y)
    if h: s.num += [[r'h_{%s%s}' % (a, a), f3(H[0, 0])], [r'h_{%s%s}' % (b, b), f3(H[1, 1])]]
    if K: s.num += [[r'K_{%s%s}' % (a, a), f3(k[0, 0])], [r'K_{%s%s}' % (b, b), f3(k[1, 1])], [r'K=h^{ab}K_{ab}', f3(np.trace(np.linalg.solve(H, k)))]]
RT = (.6, 1.2, 1.8)
def s_spheres(j):
    s, m = Scene(), nume('spheres'); u, v = np.linspace(0, np.pi, 25), np.linspace(0, 1.5*np.pi, 37)
    for k, t in enumerate(RT): sheet(s, m, t, u, v, .8 if k == j else .55, lab=r't=%.1f' % t, at=(20, 0), d=(16, 14))
    carried(s, m, [(np.pi/2, 1.5*np.pi), (np.pi/4, 1.5*np.pi), (np.pi/4, 0), (3*np.pi/4, 0)], .01, 1.8); y = (np.pi/2, 0); frame(s, m, RT[j], y, .6, cone=0, e=(.55, .55), la=dict(n=(58, 10)))
    s.dots(np.zeros(3)); s.L('c', m['X'](1.45, np.pi/4, 0), r'\ct{y^a=\mathrm{const}}', 0, -20); rd(s, m, RT[j], y, (r'\theta', r'\varphi')); return s.out()
def s_cyl(j):
    s, m = Scene(), nume('cylinders'); u, v = np.linspace(0, 1.5*np.pi, 37), np.linspace(-1.3, 1.3, 13)
    for k, t in enumerate(RT): sheet(s, m, t, u, v, .8 if k == j else .55, lab=r't=%.1f' % t, at=(0, 0), d=(4, 18))
    carried(s, m, [(0, -.8), (1.5*np.pi, -.8), (1.5*np.pi, .8), (.75*np.pi, 1.3)], .01, 1.8); s.L('c', m['X'](.9, 1.5*np.pi, .8), r'\ct{y^a=\mathrm{const}}', 0, -18)
    s.add(lines([np.array([[0, 0, -1.5], [0, 0, 1.6]])], '#222222', 6)); s.L('ax', np.array([0, 0, 1.6]), r'Z', 12, -10); y = (0, .1)
    frame(s, m, RT[j], y, .6, cone=0, e=(.55, .55), la=dict(n=(58, 12), E2=(-20, -10))); rd(s, m, RT[j], y, (r'\varphi', 'z')); return s.out()
OMS = (0, .25, .5, .75)
def s_rotating(j):
    s, m, u = Scene(), nume('rotating', OMS[j]), np.linspace(-1.5, 1.5, 13)
    for k, t in enumerate((0, 1, 2)): sheet(s, m, t, u, u, (.85, .5, .5)[k], lab=r't=%d' % t)
    y = (.75, -.75); carried(s, m, [(-1, 1), (1, .5), (-1, -.5), (0, .5)], 0, 2); s.add(lines([m['X'](np.linspace(0, 2, 41), *y)], DT_, 7)); frame(s, m, 0, y, la=dict(n=(-34, 0) if j else (-62, 0), t=(34, 6)))
    rd(s, m, 0, y, None); return s.out()
WY = (.5, 1.1, 1.7)
def s_wedge(j):
    s, m = Scene(), nume('wedge'); u, v = np.linspace(.02, 2, 13), np.linspace(-1.2, 1.2, 9)
    for k, t in enumerate((-.8, -.4, 0, .4, .8)): sheet(s, m, t, u, v, .6 if k != 2 else .85, step=2, lab=r't=%s' % ('%.1f' % t if t else '0'), at=(-1, 0), d=(28, 8))
    carried(s, m, [(q, -1.2) for q in WY], -.8, .8); y = (WY[j], -.3); frame(s, m, 0, y, .8, cone=.4, la=dict(n=(-60, -8)))
    s.add(lines([np.array([[0, -1.2, 0], [0, 1.2, 0]])], '#222222', 7)); s.L('ax', np.array([0, -1.2, 0]), r'y^1=0', -8, -22); rd(s, m, 0, y, ('1', '2')); return s.out()
def s_hyper(j):
    s, m = Scene(), nume('hyperboloids'); u, v = np.linspace(0, 1.2, 13), np.linspace(0, 2*np.pi, 49); s.cone(np.zeros(3), 3.1)
    for k, t in enumerate(RT): sheet(s, m, t, u, v, .65 if k == j else .45, step=4, lab=r't=%.1f' % t, at=(-1, 44), d=(30, 6))
    carried(s, m, [(.8, x) for x in np.linspace(0, 2*np.pi, 9)[:-1]], .01, 1.8); y = (.8, -.75); frame(s, m, RT[j], y, .6, e=(.55, .55), cone=0, la=dict(n=(66, -4)))
    s.dots(np.zeros(3)); s.L('o', np.zeros(3), r't=0', 26, 8); rd(s, m, RT[j], y, (r'\chi', r'\varphi')); return s.out()
HILL = (0, .35, .7); HP = ((0., 0.), (.35, -.75), (.9, -1.))
def s_curved(j, q):
    s, m, u = Scene(), nume('curved', .5, HILL[j]), np.linspace(-1.6, 1.6, 33)
    for k, t in enumerate((0, 1.1, 2.2)): sheet(s, m, t, u, u, (.85, .5, .5)[k], lab=r't=t_%d' % k)
    y = HP[q]; carried(s, m, [(-1.2, 1), (1, .8), (1.1, -1), (-.9, -.5)], 0, 2.2); frame(s, m, 0, y, .9, la=dict(n=(-40, -4), t=(36, 4), b=(4, -22))); rd(s, m, 0, y, None); return s.out()
