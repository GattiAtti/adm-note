# Scenes of lapse, shift, metric and extrinsic curvature.  Numerical illustration; the identities are checked in ../checks.
# Space-time g = Om^2 (-dT^2+dx^2+dy^2), slices T = F(t,x,y).  Vectors are ordered (x, y, T).
# Light cones are at 45 degrees.  The spatial coordinates agree with (x,y) on the first slice and are carried along d/dt.
import numpy as np
from . import admgeo as A
F, dlnOm, surf, lines, Mesh, R4, geo, flow, lift, hmet, Kab, beta = A.F, A.dlnOm, A.surf, A.lines, A.Mesh, A.R4, A.geo, A.flow, A.lift, A.hmet, A.Kab, A.beta
NOR, SH, DT_, DX, ED, SL, GR, CON = '#3C3489', '#0F6E56', '#D85A30', '#185FA5', '#444444', '#7F77DD', '#4A429E', '#EF9F27'
CS = [0, .5, 1., 1.9]
T0, DT = .5, 1.25
Y0, DY = np.array([-.6, -.45]), np.array([.75, -.3])
YT = np.array([.2, -.4])                 # here the sheets curve downwards, so tangent arrows are not hidden below them
up = np.array([0, 0, .012])
ip = lambda g, a, b: g['Om']**2*(a[0]*b[0] + a[1]*b[1] - a[2]*b[2])
E_ = lambda g: np.array([[1, 0, g['p'][0]], [0, 1, g['p'][1]]])

class Scene:
    def __init__(s): s.tr, s.lab, s.num = [], {}, []
    def add(s, *t): s.tr += t
    def L(s, k, p, tex, dx=0, dy=0): s.lab[k] = dict(p=R4(p), t=tex, d=[dx, dy])
    def arrow(s, p, d, col, rad=.028): M = Mesh(); M.arrow(np.asarray(p), np.asarray(d), 1, rad); s.add(M.trace(col))
    def cone(s, p, h=.55): M = Mesh(); M.cone(np.asarray(p), h); s.add(M.trace(CON, .3))
    def dots(s, P, col='#222222', size=6):
        P = np.atleast_2d(P); s.add(dict(type='scatter3d', mode='markers', x=R4(P[:, 0]), y=R4(P[:, 1]), z=R4(P[:, 2]), marker=dict(size=size, color=col), hoverinfo='skip', showlegend=False))
    def path(s, c, col, rad=.028, w=8): M = Mesh(); s.add(A.curve(c, M, w, col, rad), M.trace(col))
    def out(s): return dict(traces=s.tr, labels=s.lab, num=s.num)

def slice_(s, t, c=None, op=.9, L=1.5, n=31, grid=True, col=SL, t0=T0):
    u = np.linspace(-L, L, n); z = np.array(np.meshgrid(u, u, indexing='ij'))
    if c is not None and t > t0: z = flow(z, t0, t, c)[-1]
    G = lift(t, z); s.add(surf(G, col, op))
    if grid: Z = G + up/2; s.add(lines([Z[i] for i in range(0, n, 3)] + [Z[:, i] for i in range(0, n, 3)], GR, 2))
    else: s.add(lines([G[0], G[-1], G[:, 0], G[:, -1]], GR, 3))
    return G
def on(t, a, b, n=41): return lift(t, np.array([a[k] + np.linspace(0, 1, n)*(b[k] - a[k]) for k in (0, 1)])) + up
def hit(p, n, t):                       # where the straight normal line from p meets the slice t
    l = t - T0
    for _ in range(50):
        w = p + l*n; f = F(t, w[0], w[1]); l -= (w[2] - f[0])/(n[2] - f[1]*n[0] - f[2]*n[1])
    Q = p + l*n; assert abs(Q[2] - F(t, Q[0], Q[1])[0]) < 1e-11
    return Q
def base(c, y0=Y0, dt=DT):
    p, g = lift(T0, y0), geo(T0, *y0); Z = flow(y0, T0, T0 + dt, c); P = np.array([lift(T0 + dt*i/80, z) for i, z in enumerate(Z)])
    return p, g, P, hit(p, g['n'], T0 + dt)
f3 = lambda v: ('%.3f' % v).replace('-0.000', '0.000')

def s_slices(c):                        # (21.9)
    s = Scene()
    for k, t in enumerate((.2, 1.15, 2.1)):
        G = slice_(s, t, op=.85, grid=False); s.L(f'S{k}', G[-1, 8], r'\Sigma_{t_%d}' % k, 26, 10)
        for z in ((-.9, -.8), (.2, .1), (-.7, .9), (1., -.7)):
            p, g = lift(t, z), geo(t, *z); s.arrow(p, g['n']*.5, NOR, .022)
            if z == (1., -.7) and k == 2: s.L('n', p + g['n']*.5, r'\cn{N^\alpha}', 22, -8)
            if z == (.2, .1): s.cone(p, .4)
    p, g = lift(2.1, (-.9, -.8)), geo(2.1, -.9, -.8)
    s.arrow(p, E_(g)[1]*.6, ED, .018); s.L('v', p + E_(g)[1]*.6, r'v^\alpha\partial_\alpha t=0', 0, -22)
    return s.out()

def s_embed(c):                         # (21.10)-(21.12)
    s = Scene(); t1 = T0 + DT; H = -1.5
    u = np.linspace(-1.5, 1.5, 31); z = np.array(np.meshgrid(u, u, indexing='ij')); flat = lambda q: np.stack([q[0], q[1], 0*q[0] + H], -1)
    P = flat(z); s.add(surf(P, '#D9D6CC', .95)); Z = P + up/2
    s.add(lines([Z[i] for i in range(0, 31, 3)] + [Z[:, i] for i in range(0, 31, 3)], '#777777', 2))
    a = np.linspace(-.9, -.3, 9); b = np.linspace(-.75, -.15, 9); q = np.array(np.meshgrid(a, b, indexing='ij'))
    G0, G1 = slice_(s, T0, c, .85), slice_(s, t1, c, .5)
    q1 = flow(q, T0, t1, c)[-1]
    for X in (flat(q), lift(T0, q), lift(t1, q1)): s.add(surf(X + up, CON, 1))
    y0 = np.array([.6, .9]); a0 = np.array([*y0, H]); b0 = lift(T0, y0); b1 = lift(t1, flow(y0, T0, t1, c)[-1])
    s.dots(np.array([a0, b0, b1])); s.arrow(a0, b0 - a0, '#777777', .02)
    n = np.linspace(0, 1, 40)[:, None]; m = a0 + n*(b1 - a0) + np.array([1.1, .5, 0])*np.sin(np.pi*n); s.path(m, '#777777', .02, 6)
    s.L('y', a0, r'y^a', 22, 8); s.L('b0', b0, r'x^\alpha(t_0,y^a)', 48, 8); s.L('b1', b1, r'x^\alpha(t_1,y^a)', 0, -20)
    s.L('m0', a0 + .5*(b0 - a0), r'x_{t_0}', -20, 0); s.L('m1', m[18], r'x_{t_1}', 20, 0)
    s.L('F', P[-1, 5], r'\Sigma', 22, 10); s.L('S0', G0[-1, 5], r'\Sigma_{t_0}', 24, 10); s.L('S1', G1[-1, 5], r'\Sigma_{t_1}', 24, 40)
    return s.out()

def s_curves(c):                        # (21.13)-(21.15)
    s = Scene(); t1 = T0 + DT; G0, G1 = slice_(s, T0, c), slice_(s, t1, c, .5); p, g, P, Q = base(c, YT); E = E_(g)
    cs = [np.array([lift(T0 + DT*i/80, z) for i, z in enumerate(flow(np.array(q), T0, t1, c))]) for q in ((-.6, .75), (-.75, -.45), (.6, .6), (-.2, .15))]
    s.add(lines(cs, '#E9A58E', 5), lines([P], DT_, 8)); s.dots(np.array([p, P[-1]])); s.dots(np.array([x for q in cs for x in (q[0], q[-1])]), '#A06A55', 4)
    V = P[1] - P[0]; V = V/(DT/80)*.75
    s.arrow(p, V, DT_); s.arrow(p, E[0]*.65, ED, .024); s.arrow(p, E[1]*.65, ED, .024)
    s.L('E1', p + E[0]*.65, r'\ce{E_1^\alpha}', 14, 12); s.L('E2', p + E[1]*.65, r'\ce{E_2^\alpha}', 14, -10); s.L('dt', p + V, r'\ct{(\partial_t)^\alpha}', -36, 0)
    s.L('p', p, r'(t_0,y_0^a)', -34, 14); s.L('q', P[-1], r'(t_1,y_0^a)', 34, -14); s.L('c', cs[1][60], r'\ct{x_{y_0}^\alpha(t)}', 34, 0)
    s.L('S0', G0[-1, 5], r'\Sigma_{t_0}', 24, 10); s.L('S1', G1[-1, 5], r'\Sigma_{t_1}', 24, 10)
    return s.out()

Y1C, Y2C = '#185FA5', '#A3237F'
def s_full(c):                          # (21.10)-(21.15) together: sheets, their grids and the curves of fixed label
    s = Scene(); ts = T0 + .8*np.arange(4); u = np.linspace(-1.5, 1.5, 31); z = np.array(np.meshgrid(u, u, indexing='ij')); lat = np.arange(3, 28, 6); y0 = (21, 9); k0 = 2
    W = flow(z, T0, ts[-1], c, 90); tt = np.linspace(T0, ts[-1], len(W)); at = [int(np.argmin(abs(tt - t))) for t in ts]; assert max(abs(tt[at] - ts)) < 1e-9
    X = np.array([lift(t, w) for t, w in zip(tt, W)])                       # X[i, j, k] = x^alpha(t_i, y^1_j, y^2_k)
    assert (np.diff(X[..., 2], axis=0) > 0).all()                          # the curves run upwards through every sheet
    fx = [F(t, w[0], w[1]) for t, w in zip(ts, W[at])]; assert all((f[3] > 0).all() and (f[1]**2 + f[2]**2 < 1).all() for f in fx)   # sheets ordered and spacelike
    for n, i in enumerate(at):
        G = X[i]; s.add(surf(G, SL, (.85, .4, .32, .32)[n])); Z = G + up/2
        s.add(lines([Z[:, k] for k in range(0, 31, 3)], '#6F9CCB', 2), lines([Z[j] for j in range(0, 31, 3)], '#C98AB0', 2)); s.L(f'S{n}', G[-1, 1], r'\Sigma_{t_%d}' % n, 26, 8)
    s.add(lines([X[::5, j, k] for j in lat for k in lat if (j, k) != y0], '#E9A58E', 4)); s.dots(np.array([X[i, j, k] for i in at for j in lat for k in lat]), '#8A3A18', 3)
    i = at[k0]; j, k = y0; p = X[i, j, k]; s.add(lines([X[:, j, k]], '#C2410C', 14), lines([X[i, :, k] + up], Y1C, 12), lines([X[i, j] + up], Y2C, 12)); s.dots(p, '#111111', 8)
    s.L('p', p, r'x^\alpha(t,y^1,y^2)', 58, 18); s.L('t', X[(at[0] + at[1])//2, j, k], r'\ct{t}\text{ varies}', 40, 4); s.L('y1', X[i, 3, k], r'\cx{y^1}\text{ varies}', -8, 20); s.L('y2', X[i, j, 27], r'\cy{y^2}\text{ varies}', 30, -14)
    return s.out()

def s_shift(c):                         # (21.16)
    s = Scene(); t1 = T0 + DT; G0, G1 = slice_(s, T0, c), slice_(s, t1, c, .5); p, g, P, Q = base(c); q = P[-1]
    s.cone(p, .6); s.dots(np.array([p, q])); s.dots(Q, NOR); s.arrow(p, Q - p, NOR, .03); s.L('n', p + .6*(Q - p), r'\cn{N\,N^\alpha dt}', -46, 0)
    if c: s.arrow(p, q - p, DT_); s.path(on(t1, Q, q), SH, .03, 9); s.L('b', (Q + q)/2, r'\cs{E_a^\alpha N^a dt}', 0, -24); s.L('dt', p + .6*(q - p), r'\ct{(\partial_t)^\alpha dt}', 46, 8)
    s.L('p', p, r'y^a', -20, 14); s.L('q', q, r'y^a', 24, -14)
    s.L('S0', G0[-1, 5], r'\Sigma_t', 22, 10); s.L('S1', G1[-1, 5], r'\Sigma_{t+dt}', 30, 10)
    b = beta(c, *Y0); V = g['lapse']*g['n']/g['Om'] + b@E_(g); B = b@E_(g)
    s.num = [[r'N', f3(g['lapse'])], [r'\sqrt{h_{ab}N^aN^b}', f3(np.sqrt(max(ip(g, B, B), 0)))], [r'g_{\alpha\beta}(\partial_t)^\alpha(\partial_t)^\beta', f3(ip(g, V, V))]]
    return s.out()

def s_line(c):                          # (21.17), (21.18)
    s = Scene(); t1 = T0 + DT; G0, G1 = slice_(s, T0, c, .75), slice_(s, t1, c, .4); p, g, P, Q = base(c); q1 = P[-1]
    q2 = lift(t1, flow(Y0 + DY, T0, t1, c)[-1])
    s.arrow(p, Q - p, NOR, .03); s.arrow(p, q2 - p, DX, .032); s.path(on(t1, Q, q2), SH, .032, 10)
    if c: s.path(on(t1, Q, q1), '#5DB59B', .022, 6); s.L('b', (Q + q1)/2, r'\cs{N^a dt}', -10, -22)
    s.path(on(t1, q1, q2), ED, .022, 6); s.dots(np.array([p, q1])); s.dots(Q, NOR); s.dots(q2, DX)
    s.L('n', p + .55*(Q - p), r'\cn{N\,dt}', -32, 0); s.L('x', p + .55*(q2 - p), r'\cx{dx^\alpha}', 28, 10)
    s.L('h', .4*Q + .6*q2, r'\cs{dy^a+N^a dt}', 0, 26); s.L('dy', (q1 + q2)/2, r'\ce{dy^a}', 24, -14)
    s.L('p', p, r'(t,y^a)', -28, 14); s.L('q2', q2, r'(t+dt,\,y^a+dy^a)', 62, 8); s.L('q1', q1, r'(t+dt,\,y^a)', 30, -20)
    s.L('S0', G0[-1, 5], r'\Sigma_t', 22, 10); s.L('S1', G1[-1, 5], r'\Sigma_{t+dt}', 30, 10)
    b = beta(c, *Y0); E = E_(g); V = g['lapse']*g['n']/g['Om'] + b@E; h = hmet(T0, *Y0); e = .1; dx = V*e + e*DY@E; w = e*DY + b*e
    s.num = [[r'g_{\alpha\beta}dx^\alpha dx^\beta', f3(100*ip(g, dx, dx))], [r'-N^2dt^2', f3(-100*(g['lapse']*e)**2)], [r'h_{ab}(dy^a+N^adt)(dy^b+N^bdt)', f3(100*w@h@w)]]
    assert abs(ip(g, dx, dx) + (g['lapse']*e)**2 - w@h@w) < 1e-12
    return s.out()

def s_comp(c):                          # (21.19), (21.20)
    s = Scene(); p, g, P, Q = base(c, YT); E = E_(g); G0 = slice_(s, T0, op=.8); b = beta(c, *YT); N = g['lapse']; V = N*g['n']/g['Om'] + b@E
    s.cone(p, .9); k = .7; U = Mesh(); U.add(np.array([p, p + k*E[0], p + k*(E[0] + E[1]), p + k*E[1]]) + up, [[0, 1, 2], [0, 2, 3]]); s.add(U.trace('#9A9A9A', .75))
    s.arrow(p, k*E[0], ED, .026); s.arrow(p, k*E[1], ED, .026); s.arrow(p, k*V, DT_, .03); s.arrow(p, k*N*g['n']/g['Om'], NOR, .02)
    if c: s.arrow(p, k*b@E + 0*up, SH, .028); s.L('b', p + k*b@E, r'\cs{E_a^\alpha N^a}', 34, 12)
    s.L('E1', p + k*E[0], r'\ce{E_1^\alpha}', 14, 14); s.L('E2', p + k*E[1], r'\ce{E_2^\alpha}', -6, -18); s.L('t', p + k*V, r'\ct{(\partial_t)^\alpha}', 34, -8); s.L('n', p + k*N*g['n']/g['Om'], r'\cn{N\,N^\alpha}', -36, -8)
    s.L('S0', G0[-1, 5], r'\Sigma_t', 22, 10); h = hmet(T0, *YT)
    assert max(abs(ip(g, V, V) + N*N - b@h@b), *abs(np.array([ip(g, V, e) for e in E]) - h@b), abs(np.array([[ip(g, x, y) for y in E] for x in E]) - h).max()) < 1e-12
    s.num = [[r'g_{tt}=-N^2+N_aN^a', f3(ip(g, V, V))], [r'g_{1t}=N_1', f3(ip(g, V, E[0]))], [r'g_{2t}=N_2', f3(ip(g, V, E[1]))], [r'h_{11}', f3(h[0, 0])], [r'h_{12}', f3(h[0, 1])], [r'h_{22}', f3(h[1, 1])]]
    return s.out()

def s_inverse(c):                       # (21.21)-(21.24)
    s = Scene(); t1 = T0 + DT; p, g, P, Q = base(c, YT); q = P[-1]; E = E_(g)
    G0 = slice_(s, T0, c, .8, grid=False)
    for k in (1, 2): slice_(s, T0 + DT*k/3, c, .2, grid=False)
    G1 = slice_(s, t1, c, .35, grid=False); v = np.linspace(-1.2, 1.2, 25)
    for a, col in ((0, '#C9A227'), (1, '#4FA3A0')):
        z = np.array([np.full(25, YT[0]), v]) if a == 0 else np.array([v, np.full(25, YT[1])]); W = flow(z, T0, t1, c)
        X = np.array([lift(T0 + DT*i/80, W[i]) for i in range(0, 81, 5)]); s.add(surf(X, col, .4)); s.add(lines([X[0], X[-1]], col, 4)); s.L(f'y{a}', X[9, -1 if a == 0 else 24], r'y^%d=\mathrm{const}' % (a + 1), 10, -14)
    s.arrow(p, .6*E[0], ED, .024); s.arrow(p, .6*E[1], ED, .024); s.arrow(p, Q - p, NOR, .032); s.dots(np.array([p, q])); s.dots(Q, NOR); s.add(lines([P], DT_, 7))
    if c: s.path(on(t1, q, Q), SH, .03, 9); s.L('b', (Q + q)/2, r'\cs{-N^a dt}', 0, -22)
    s.L('n', p + .5*(Q - p), r'\cn{N\,N^\alpha dt}', -46, 0); s.L('E1', p + .6*E[0], r'\ce{E_1^\alpha}', 14, 14); s.L('E2', p + .6*E[1], r'\ce{E_2^\alpha}', 16, -12)
    s.L('t', P[45], r'\ct{\partial_t}', 20, 4); s.L('S0', G0[-1, 3], r'\Sigma_t', 22, 10); s.L('S1', G1[-1, 3], r'\Sigma_{t+dt}', 30, 10)
    h = hmet(T0, *YT); b = beta(c, *YT); N = g['lapse']; J = np.column_stack([N*g['n']/g['Om'] + b@E, *E]); gi = np.linalg.inv(J.T@np.diag([1, 1, -1])@J*g['Om']**2); hi = np.linalg.inv(h)
    assert max(abs(gi[0, 0] + N**-2), abs(gi[0, 1:] - b/N**2).max(), abs(gi[1:, 1:] - hi + np.outer(b, b)/N**2).max()) < 1e-12
    s.num = [[r'g^{tt}=-1/N^2', f3(gi[0, 0])], [r'g^{1t}=N^1/N^2', f3(gi[0, 1])], [r'g^{2t}=N^2/N^2', f3(gi[0, 2])], [r'h^{11}', f3(hi[0, 0])], [r'g^{11}', f3(gi[1, 1])]]
    s.num[2][0] = r'g^{2t}=N^{a=2}/N^2'; s.num[1][0] = r'g^{1t}=N^{a=1}/N^2'
    return s.out()

def s_volume(c):                        # (21.25)
    s = Scene(); G0 = slice_(s, T0, op=.45); p, g, P, Q = base(c, YT); E = E_(g); N = g['lapse']; b = beta(c, *YT); k = .8; up3 = N*g['n']/g['Om']; V = up3 + b@E
    I = [[0, 1, 3], [0, 3, 2], [4, 5, 7], [4, 7, 6], [0, 1, 5], [0, 5, 4], [2, 3, 7], [2, 7, 6], [0, 2, 6], [0, 6, 4], [1, 3, 7], [1, 7, 5]]
    def box(H, col, op, w):
        v = np.array([p + k*(i*E[0] + j*E[1] + m*H) for m in (0, 1) for i in (0, 1) for j in (0, 1)]); M = Mesh(); M.add(v, I); t = M.trace(col, op, flatshading=True)
        s.add(t, lines([v[[a, b_]] for a, b_ in ((0, 1), (0, 2), (1, 3), (2, 3), (4, 5), (4, 6), (5, 7), (6, 7), (0, 4), (1, 5), (2, 6), (3, 7))], col, w))
    box(up3, NOR, .28, 5)
    if c: box(V, DT_, .28, 5)
    s.arrow(p, k*E[0], ED, .026); s.arrow(p, k*E[1], ED, .026); s.arrow(p, k*up3, NOR, .03); s.L('n', p + k*up3, r'\cn{N\,N^\alpha dt}', -48, -6)
    if c: s.arrow(p, k*V, DT_, .028); s.L('t', p + k*V, r'\ct{(\partial_t)^\alpha dt}', 50, -10)
    s.L('E1', p + k*E[0], r'\ce{E_1^\alpha dy^1}', 18, 16); s.L('E2', p + k*E[1], r'\ce{E_2^\alpha dy^2}', -10, 20); s.L('A', p + k*(E[0] + E[1])/2, r'\sqrt h\,d^2y', 0, 0); s.L('S0', G0[-1, 5], r'\Sigma_t', 22, 10)
    vol = lambda H: g['Om']**3*abs(np.linalg.det(np.array([H, *E]))); rh = np.sqrt(np.linalg.det(hmet(T0, *YT))); assert abs(vol(V) - N*rh) < 1e-12 > abs(vol(up3) - N*rh)
    s.num = [[r'N', f3(N)], [r'\sqrt h', f3(rh)], [r'N\sqrt h', f3(N*rh)], [r'\sqrt g\ \text{(slanted box)}', f3(vol(V))]]
    return s.out()

YR = np.array([.1, .05]); DR = .75
def rates(c, y):                        # h-dot, 2NK, L_N h at y on the first slice, in the carried coordinates
    e = 1e-3; g = geo(T0, *y); I2 = np.eye(2)
    def hc(t):                          # h_ab(t,y) by pulling back along the flow
        J = np.column_stack([(flow(y + e*I2[k], T0, t, c, 2)[-1] - flow(y - e*I2[k], T0, t, c, 2)[-1])/(2*e) for k in (0, 1)]); return J.T@hmet(t, *flow(y, T0, t, c, 2)[-1])@J
    hd = (hc(T0 + e) - hc(T0 - e))/(2*e); b = beta(c, *y); h = hmet(T0, *y)
    dh = [(hmet(T0, *(y + e*I2[k])) - hmet(T0, *(y - e*I2[k])))/(2*e) for k in (0, 1)]; dB = np.array([(beta(c, *(y + e*I2[k])) - beta(c, *(y - e*I2[k])))/(2*e) for k in (0, 1)])
    return hd, 2*g['lapse']*Kab(T0, *y), b[0]*dh[0] + b[1]*dh[1] + dB@h + (dB@h).T
def s_curv(c):                          # (21.26)-(21.28)
    s = Scene(); t1 = T0 + DR; G0, G1 = slice_(s, T0, op=.85), slice_(s, t1, c, .45, grid=False)
    h = hmet(T0, *YR); a = np.linspace(0, 2*np.pi, 73); W = np.linalg.inv(np.linalg.cholesky(h)).T; r = .55; z = YR[:, None] + r*W@np.array([np.cos(a), np.sin(a)])
    o = flow(z, T0, t1, 0); m = flow(z, T0, t1, c)
    for w, col, use in ((o, NOR, True), (m, DT_, c > 0)):
        if use: X = np.array([lift(T0 + DR*i/80, w[i]) for i in range(0, 81, 8)]); s.add(surf(X, col, .22), lines([X[:, j] for j in range(0, 72, 9)], col, 3), lines([X[-1] + up], col, 9))
    s.add(lines([lift(T0, z) + up], '#222222', 9)); q0, qn, qt = lift(T0, YR), lift(t1, flow(YR, T0, t1, 0)[-1]), lift(t1, flow(YR, T0, t1, c)[-1]); s.dots(np.array([q0]))
    if c: s.path(on(t1, qn, qt), SH, .03, 8); s.L('b', (qn + qt)/2, r'\cs{N^adt}', 0, -20)
    s.L('r0', lift(T0, z[:, 54]), r'h_{ab}u^au^b=r^2', 0, 24); s.L('rn', lift(t1, o[-1][:, 30]), r'\cn{\text{along }N\,N^\alpha}', -50, -14)
    if c: s.L('rt', lift(t1, m[-1][:, 6]), r'\ct{\text{along }\partial_t}', 46, -12)
    s.L('S0', G0[-1, 2], r'\Sigma_t', 22, 10); s.L('S1', G1[-1, 14], r'\Sigma_{t+dt}', 30, 10)
    hd, k, l = rates(c, YR); assert abs(hd - k - l).max() < 1e-5, abs(hd - k - l).max()
    for i, j in ((0, 0), (0, 1), (1, 1)): n = f'{i+1}{j+1}'; s.num += [[r'\dot h_{%s}' % n, f3(hd[i, j])], [r'2NK_{%s}' % n, f3(k[i, j])], [r'(L_Nh)_{%s}' % n, f3(l[i, j])]]
    return s.out()

YK = np.array([.3, .05])
def s_normals(c):                       # (21.29)-(21.32)
    s = Scene(); G0 = slice_(s, T0, op=.8); p, g = lift(T0, YK), geo(T0, *YK); h, K = hmet(T0, *YK), Kab(T0, *YK)
    lo = np.linalg.cholesky(h); w, U = np.linalg.eigh(np.linalg.solve(lo, np.linalg.solve(lo, K).T)); v = np.linalg.solve(lo.T, U[:, np.argmax(abs(w))]); v = v*np.sign(v[0]); kv = v@K@v; V = v@E_(g)
    eta = np.array([1, 1, -1])
    def conn(x, a, b): _, ox, oy = dlnOm(x[0], x[1]); o = np.array([ox, oy, 0]); return -((o@a)*b + (o@b)*a - (a*b*eta).sum()*o)
    def geod(sg, S=1.5, n=300):
        q, u, H, out = p.copy(), sg*V, S/n, [p]
        for _ in range(n):
            f = lambda q, u: (u, conn(q, u, u)); k1 = f(q, u); k2 = f(q + H/2*k1[0], u + H/2*k1[1]); k3 = f(q + H/2*k2[0], u + H/2*k2[1]); k4 = f(q + H*k3[0], u + H*k3[1])
            q = q + H/6*(k1[0] + 2*k2[0] + 2*k3[0] + k4[0]); u = u + H/6*(k1[1] + 2*k2[1] + 2*k3[1] + k4[1]); out.append(q)
        return np.array(out)
    def tof(q):
        t = T0
        for _ in range(30): f = F(t, q[0], q[1]); t -= (f[0] - q[2])/f[3]
        return t
    a, b = geod(1), geod(-1); e = 10; H = 1.5/300; meas = (tof(a[e]) + tof(b[e]) - 2*T0)/2/(e*H)**2; pred = -kv/2/g['lapse']
    print(f'geodesic tangent to the slice: dt/s^2 = {meas:.5f}, -K(v,v)/2N = {pred:.5f}, K(v,v) = {kv:.4f}'); assert abs(meas - pred) < 2e-3
    s.add(lines([np.vstack([b[::-1], a])], DX, 8)); Zs = [lift(T0, q[:, :2].T) for q in (a, b)]; s.add(lines([np.vstack([Zs[1][::-1], Zs[0]]) + up], '#222222', 6))
    s.add(lines([np.array([q[i], Z[i]]) for q, Z in zip((a, b), Zs) for i in (120, 180, 240, 300)], '#8A8A8A', 3)); k = .6*g['Om']
    for q, Z, m in zip((a, b), Zs, (1, -1)):
        W = g['n']/g['Om']; x = Z[0]
        for i in range(1, 241):                                     # carry the normal along the slice curve
            d = Z[i] - Z[i-1]; mid = (Z[i] + Z[i-1])/2; k1 = conn(mid, d, W); W = W + conn(mid, d, W + k1/2)
        gg = geo(T0, *Z[240][:2]); n = gg['n']/gg['Om']; x = Z[240]; assert abs((W*W*eta).sum()*gg['Om']**2 + 1) < 1e-4
        s.arrow(x, k*W, '#9A9A9A', .024); s.arrow(x, k*n, NOR, .028); s.arrow(x + k*W, k*(n - W), DT_, .022)
        if m == 1: s.L('d', x + k*(W + n)/2, r'\ct{\delta N^\alpha}', 8, -20); s.L('pt', x + .6*k*W, r'\text{carried}', 36, 8)
    s.arrow(p, k*g['n']/g['Om'], NOR, .03); s.L('n', p + k*g['n']/g['Om'], r'\cn{N^\alpha}', -20, -8); s.dots(p)
    s.L('g', a[-1], r'\cx{\text{geodesic}}', 36, -6); s.L('S0', G0[4, 0], r'\Sigma_t', 0, 16); s.L('c', Zs[1][-1], r'\text{curve in }\Sigma_t', -10, 22)
    s.num = [[r'K_{ab}v^av^b', f3(kv)], [r'-K_{ab}v^av^b/2N', f3(pred)], [r'\delta t/s^2\ \text{(geodesic)}', f3(meas)]]
    return s.out()

def s_lie(c):                           # (21.33)-(21.38)
    s = Scene(); t1 = T0 + DT; G0, G1 = slice_(s, T0, c, .8), slice_(s, t1, c, .35); p, g, P, Q = base(c); k = .75; u = np.linspace(0, k, 13)
    ed = [np.array([Y0[0] + u, 0*u + Y0[1]]), np.array([0*u + Y0[0], Y0[1] + u]), np.array([Y0[0] + u, 0*u + Y0[1] + k]), np.array([0*u + Y0[0] + k, Y0[1] + u])]
    for i, q in enumerate(ed):
        w = flow(q, T0, t1, c); X = np.array([lift(T0 + DT*j/80, w[j]) for j in range(0, 81, 5)]); s.add(surf(X, DT_, .2), lines([X[j] + up for j in (4, 8, 12)], '#A0A0A0', 3), lines([X[:, 0], X[:, -1]], DT_, 6))
        if i < 2: s.path(X[0] + up, ED, .026, 8); s.path(X[-1] + up, ED, .026, 8); s.L(f'a{i}', X[0, 11], r'\ce{E_%d^\alpha}' % (i + 1), 0, 20); s.L(f'b{i}', X[-1, 9], r'\ce{E_%d^\alpha}' % (i + 1), 0, -18)
        else: s.add(lines([X[0] + up, X[-1] + up], ED, 4))
    s.L('t', P[40], r'\ct{\partial_t}', -22, 0); s.L('p', p, r'h_{ab}(t)', -34, 14); s.L('q', P[-1], r'h_{ab}(t+dt)', -46, -14)
    s.L('S0', G0[-1, 2], r'\Sigma_t', 22, 10); s.L('S1', G1[-1, 12], r'\Sigma_{t+dt}', 30, 10)
    hd, kk, l = rates(c, Y0); assert abs(hd - kk - l).max() < 1e-5
    for i, j in ((0, 0), (0, 1), (1, 1)): n = f'{i+1}{j+1}'; s.num += [[r'\dot h_{%s}' % n, f3(hd[i, j])], [r'2NK_{%s}' % n, f3(kk[i, j])], [r'\bar\nabla_{%d}N_{%d}+\bar\nabla_{%d}N_{%d}' % (i+1, j+1, j+1, i+1), f3(l[i, j])]]
    return s.out()

SC = dict(slices=(s_slices, 0), embed=(s_embed, 1), curves=(s_curves, 1), full=(s_full, 1), shift=(s_shift, 1), line=(s_line, 1), comp=(s_comp, 1), inverse=(s_inverse, 1), volume=(s_volume, 1), curv=(s_curv, 1), normals=(s_normals, 0), lie=(s_lie, 1))
