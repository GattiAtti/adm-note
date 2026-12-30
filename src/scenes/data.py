# Initial data drawn on one sheet: the general picture, and the two waves on a torus of the simulation in ../live/waves.html.
import numpy as np
from . import admgeo as A, wallgeo as W
from .adm import Scene, NOR, SL, GR, T0, up
RED, BLUE, RING = '#C2410C', '#185FA5', '#222222'
f3 = lambda v: ('%.3f' % (v + 0.)).replace('-0.000', '0.000')
LAT = [np.array([a, b]) for a in (-1.1, -.4, .3, 1.0) for b in (-1.1, -.4, .3, 1.0)]; MARK = 6; RHO = .24; LATER = .8

def ring(z, h, r=RHO, n=49):                                 # points at distance r from z in the metric h (to lowest order)
    a = np.linspace(0, 2*np.pi, n); return z[:, None] + r*np.linalg.inv(np.linalg.cholesky(h)).T@np.array([np.cos(a), np.sin(a)])
def principal(h, K):                                         # K_ab v^b = k h_ab v^b, with h(v, v) = 1
    L = np.linalg.cholesky(h); Li = np.linalg.inv(L); k, U = np.linalg.eigh(Li@K@Li.T); V = Li.T@U; assert np.allclose(V.T@h@V, np.eye(2)) and np.allclose(V.T@K@V, np.diag(k)); return k, V.T
def bars(s, curve, k, V, scale):                              # one double bar per principal direction, red = stretching, blue = squeezing
    for q, v in zip(k, V):
        l = scale*abs(q)
        if l > .01: s[int(q > 0)].append(curve(v*l))
def s_initial(j):                                            # 0 the sheet, 1 h_ab, 2 K_ab, 3 a little later
    s = Scene(); u = np.linspace(-1.5, 1.5, 31); z = np.array(np.meshgrid(u, u, indexing='ij')); G = A.lift(T0, z)
    if j == 2: s.add(W.surf(G, None, .95, surfacecolor=W.R4(A.trK(T0, *z)), cmin=-1, cmax=1, colorscale=[[0, '#85B7EB'], [.5, '#F3F1EC'], [1, '#F0997B']]))
    else: s.add(W.surf(G, SL, .9 if j < 3 else .8))
    Z = G + up/2; s.add(W.lines([Z[i] for i in range(0, 31, 3)] + [Z[:, i] for i in range(0, 31, 3)], GR if j != 2 else '#A9A6C9', 2)); s.L('S', G[-1, 5], r'\Sigma_0', 24, 10)
    m = LAT[MARK]; h, K = A.hmet(T0, *m), A.Kab(T0, *m); on = lambda q: A.lift(T0, q) + 1.6*up
    if j == 0: s.dots(A.lift(T0, m) + up); s.L('p', A.lift(T0, m), r'y^a', 0, -18); s.L('y1', G[15, 0], r'y^1', -8, 18); s.L('y2', G[-1, 21], r'y^2', 22, 8)
    if j in (1, 3): s.add(W.lines([on(ring(q, A.hmet(T0, *q))) for q in LAT], RING, 6)); s.L('h', on(ring(m, h))[36], r'h_{ab}', 0, 20)
    if j == 2:
        g = ([], [])
        for q in LAT: k, V = principal(A.hmet(T0, *q), A.Kab(T0, *q)); bars(g, lambda w, q=q: on(q[:, None] + np.linspace(-1, 1, 15)*w[:, None]), k, V, .3)
        for c, col in zip(g, (BLUE, RED)):
            if c: s.add(W.lines(c, col, 11))
        s.L('K', A.lift(T0, m), r'K_{ab}', 0, 26)
    if j == 3:
        t1 = T0 + LATER; G1 = A.lift(t1, z); s.add(W.surf(G1, SL, .3), W.lines([G1[0], G1[-1], G1[:, 0], G1[:, -1]], GR, 3)); s.L('S1', G1[-1, 5], r'\Sigma_{dt}', 26, 6)
        for q in LAT: P = A.flow(q, T0, t1, 0); s.path(np.array([A.lift(T0 + LATER*i/80, P[i]) for i in range(0, 81, 4)]), NOR, .018, 5)
        s.add(W.lines([A.lift(t1, A.flow(ring(q, A.hmet(T0, *q)), T0, t1, 0)[-1]) + up for q in LAT], RED, 6)); P = A.flow(m, T0, t1, 0); s.L('n', A.lift(T0 + LATER/2, P[40]), r'\cn{N\,N^\alpha dt}', -46, 0)
    if j: s.num = [[r'h_{%s}' % n, f3(h[a, b])] for n, a, b in (('11', 0, 0), ('12', 0, 1), ('22', 1, 1))]
    if j > 1: s.num += [[r'K_{%s}' % n, f3(K[a, b])] for n, a, b in (('11', 0, 0), ('12', 0, 1), ('22', 1, 1))] + [[r'K', f3(float(A.trK(T0, *m)))]]
    return s.out()

# ---- two waves: free data psi and Pihat, then W_i and u from the constraints (Lambda = -1, 8 pi G = 1, K = 0), as in the simulation
OFF = .7; N_ = 128; AMPS = (.6, 1., 1.4)
def waves(amp, n=N_):
    x = np.arange(n)*2*np.pi/n - np.pi; X, Y = np.meshgrid(x, x, indexing='ij'); psi, P = np.zeros((n, n)), np.zeros((n, n))
    for a, x0, y0, th, s1, s2 in ((1., -1.5, -OFF/2, .15, .38, .7), (-.8, 1.4, OFF/2, np.pi - .35, .45, .6)):
        for i in (-1, 0, 1):
            for j in (-1, 0, 1):
                p, q = X - x0 + 2*np.pi*i, Y - y0 + 2*np.pi*j; l, w = p*np.cos(th) + q*np.sin(th), q*np.cos(th) - p*np.sin(th); f = amp*a*np.exp(-l*l/(2*s1*s1) - w*w/(2*s2*s2)); psi += f; P += l/s1**2*f
    f = np.fft.fftfreq(n, 1/n); f1 = f.copy(); f1[n//2] = 0; k1, k2 = np.meshgrid(f1, f1, indexing='ij'); q2 = np.add.outer(f*f, f*f); F, I = np.fft.fft2, lambda v: np.fft.ifft2(v).real
    d = lambda v, k: I(1j*k*F(v)); lap = lambda v: I(-q2*F(v)); px, py = d(psi, k1), d(psi, k2)
    M = np.array([[(px*px).mean(), (px*py).mean()], [(px*py).mean(), (py*py).mean()]]); v = np.linalg.solve(M, [-(P*px).mean(), -(P*py).mean()]); P = P + v[0]*px + v[1]*py       # total momentum zero
    iq = np.where(q2 > 0, -1/np.where(q2 > 0, q2, 1), 0); W1, W2 = I(iq*F(P*px)), I(iq*F(P*py)); a, b = d(W1, k1) - d(W2, k2), d(W2, k1) + d(W1, k2); S, q = px**2 + py**2, 2*(a*a + b*b) + P**2; u = np.zeros((n, n))
    for _ in range(40):
        r = 2*lap(u) - 2*np.exp(2*u) + q*np.exp(-2*u) + S; res = abs(r).max()
        if res < 1e-9: break
        w = 4*np.exp(2*u) + 2*q*np.exp(-2*u); pc = lambda v: I(F(v)/(2*q2 + w.mean())); s = 0*u; z = pc(r); p = z; rz = (r*z).sum()
        for _ in range(80):
            Ap = w*p - 2*lap(p); al = rz/(p*Ap).sum(); s = s + al*p; r = r - al*Ap
            if abs(r).max() < 1e-3*res: break
            z = pc(r); rn = (r*z).sum(); p = z + rn/rz*p; rz = rn
        u = u + s
    e = np.exp(2*u); mom = max(abs(d(a, k1) + d(b, k2) - P*px).max(), abs(d(b, k1) - d(a, k2) - P*py).max())                     # momentum constraint times e^{2u}
    ham = abs(-2*lap(u)/e - 2*(a*a + b*b)/e**2 - (P/e)**2 - S/e + 2).max()                                                              # Rbar - K_ij K^ij - (Pi^2 + |D psi|^2) - 2 Lambda
    return dict(x=x, psi=psi, P=P, u=u, a=a, b=b, e=e, ham=ham, mom=mom)
MEMO = {}
def s_waves(i, j):                                           # j: 0 psi, 1 Pihat, 2 scale, 3 K_ij
    if i not in MEMO: MEMO[i] = waves(AMPS[i]); print(f'waves, strength {AMPS[i]}: Hamiltonian constraint {MEMO[i]["ham"]:.1e}, momentum constraint {MEMO[i]["mom"]:.1e}'); assert MEMO[i]['ham'] < 1e-6 and MEMO[i]['mom'] < 1e-6
    D = MEMO[i]; s = Scene(); st = 2; w = lambda v: np.pad(v, ((0, 1), (0, 1)), mode='wrap')[::st, ::st]; x = np.append(D['x'], np.pi)[::st]; X, Y = np.meshgrid(x, x, indexing='ij'); pi = r'\hat\Pi'
    v = (D['psi'], D['P'], D['u'] - D['u'].mean(), D['u'] - D['u'].mean())[j]; sc = (1.1, .3, 3., 0.)[j]; top = (1., 3., .45, .45)[j]; H = sc*w(v); G = np.stack([X, Y, H], -1)
    pal = [[0, '#2F6FB3'], [.5, '#CBC7EA'], [1, '#D85A30']] if j < 2 else [[0, '#D6D3F0'], [1, '#6A61CF']]
    s.add(W.surf(G, None, 1., surfacecolor=W.R4(w(v)), cmin=-top, cmax=top, colorscale=pal)); Z = G + np.array([0, 0, .02]); m = len(x) - 1
    s.add(W.lines([Z[k] for k in range(0, m + 1, 4)] + [Z[:, k] for k in range(0, m + 1, 4)], '#8D89B8', 1.5))
    if j == 3:
        g = ([], []); kk = np.sqrt(D['a']**2 + D['b']**2)/D['e']; big = max(abs(MEMO[k]['a']/MEMO[k]['e']).max() for k in MEMO); st2 = N_//16
        for p in range(st2//2, N_, st2):
            for q in range(st2//2, N_, st2):
                K = np.array([[D['a'][p, q], D['b'][p, q]], [D['b'][p, q], -D['a'][p, q]]]); k, V = principal(D['e'][p, q]*np.eye(2), K); c = np.array([D['x'][p], D['x'][q], .05])
                bars(g, lambda w_, c=c: np.array([c - [*w_, 0], c + [*w_, 0]]), k, V, .42)
        for c, col in zip(g, (BLUE, RED)): s.add(W.lines(c, col, 8))
    t = (r'\psi', pi, r'e^{u}', r'K_{ij}')[j]; p = np.unravel_index(np.argmax(abs(H) if j < 2 else w(D['e'])), H.shape); s.L('f', G[p], t, 0, -20 if H[p] >= 0 else 22); s.L('S', np.array([np.pi, -np.pi, H[-1, 0]]), r'\Sigma_0', 20, 10)
    area = D['e'].mean()*4*np.pi**2; s.num = [[r'\max|\psi|', f3(abs(D['psi']).max())], [r'e^{u}_{\min}', f3(np.exp(D['u'].min()))], [r'e^{u}_{\max}', f3(np.exp(D['u'].max()))], [r'\max\sqrt{K_{ij}K^{ij}}\,\ell', f3((np.sqrt(2*(D['a']**2 + D['b']**2))/D['e']).max())], [r'\text{area}/\ell^2', '%.2f' % area]]
    return s.out()
