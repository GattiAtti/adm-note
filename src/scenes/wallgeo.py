# Geometry of a timelike wall in a curved 2+1 dimensional space-time, and drawing helpers.  Numerical illustration.
# Metric g = Om^2 (-dT^2 + dx^2 + dy^2); slices T = F(t,x,y); wall B = normal flow of the edge of Sigma_i.
# Vectors are ordered (x, y, T).
import numpy as np

TM, NP, NT = 2.6, 128, 160
eta = lambda a, b: a[..., 0]*b[..., 0] + a[..., 1]*b[..., 1] - a[..., 2]*b[..., 2]

def lump(x, y, a, b, c, w):
    X, Y = x - b, y - c
    e = a*np.exp(-(X*X + Y*Y)/w)
    return np.array([e, -2*X/w*e, -2*Y/w*e, (4*X*X/w**2 - 2/w)*e, 4*X*Y/w**2*e, (4*Y*Y/w**2 - 2/w)*e])

def F(t, x, y):
    u = t/TM
    p = lump(x, y, .55, .5, .2, 1.1)
    q = lump(x, y, .5, -.5, .4, 1.) + lump(x, y, -.4, .7, -.6, .9)
    m = (1 - u)*p + u*q
    return t + m[0], m[1], m[2], 1 + (q[0] - p[0])/TM, m[3:]

def dlnOm(x, y):
    l = lump(x, y, .6, -.2, .1, 1.8)
    return 1 + l[0], l[1]/(1 + l[0]), l[2]/(1 + l[0])

def lapse(t, x, y):                       # lapse with respect to the flat metric
    _, a, b, Ft, _ = F(t, x, y)
    return Ft/np.sqrt(1 - a*a - b*b)

def flow(R):
    ph = 2*np.pi*np.arange(NP)/NP
    w = .13*np.exp(1.4 - R)
    r = R*(1 + w*np.cos(3*ph + .5) + .5*w*np.sin(2*ph))
    z = np.array([r*np.cos(ph), r*np.sin(ph)])
    def v(t, z):
        _, a, b, Ft, _ = F(t, *z)
        return np.array([a, b])*Ft/(1 - a*a - b*b)
    out, h = [z], TM/NT
    for i in range(NT):
        t = i*h
        k1 = v(t, z); k2 = v(t + h/2, z + h/2*k1); k3 = v(t + h/2, z + h/2*k2); k4 = v(t + h, z + h*k3)
        z = z + h/6*(k1 + 2*k2 + 2*k3 + k4)
        out.append(z)
    return np.array(out).transpose(0, 2, 1)          # (time, angle, 2)

def wall(R):
    E = flow(R)
    t = np.linspace(0, TM, NT + 1)[:, None]
    x, y = E[..., 0], E[..., 1]
    T, a, b, Ft, _ = F(t, x, y)
    s = np.sqrt(1 - a*a - b*b)
    X = np.stack([x, y, T], -1)
    N = np.stack([a/s, b/s, 1/s], -1)
    k = 1j*np.fft.fftfreq(NP, 1/NP)[None, :, None]
    c = np.fft.fft(X, axis=1)
    X1, X2 = np.fft.ifft(k*c, axis=1).real, np.fft.ifft(k*k*c, axis=1).real
    r = np.cross(N, X1); r[..., 2] *= -1
    r /= np.sqrt(eta(r, r))[..., None]
    r *= np.sign(r[..., 0]*x + r[..., 1]*y)[..., None]
    acc = np.gradient(N, TM/NT, axis=0, edge_order=2)/(Ft/s)[..., None]
    Om, ox, oy = dlnOm(x, y)
    dn = r[..., 0]*ox + r[..., 1]*oy
    kS0, ra0 = -eta(r, X2)/eta(X1, X1), eta(r, acc)
    return dict(R=R, E=E, X=X, N=N, r=r, X1=X1, kS0=kS0, ra0=ra0, kS=(kS0 + dn)/Om, ra=(ra0 + dn)/Om)

def check(w):
    t = np.linspace(0, TM, NT + 1)[:, None]
    x, y, r, h = w['E'][..., 0], w['E'][..., 1], w['r'], 1e-4
    dl = (np.log(lapse(t, x + h*r[..., 0], y + h*r[..., 1])) - np.log(lapse(t, x - h*r[..., 0], y - h*r[..., 1])))/(2*h)
    gb = 0
    g, wt = np.polynomial.legendre.leggauss(40); g, wt = (g + 1)/2, wt/2
    for i in (0, NT//2, NT):                          # Gauss-Bonnet on Sigma_t (flat ambient metric)
        lhs = np.sum(w['kS0'][i]*np.sqrt(eta(w['X1'][i], w['X1'][i])))*2*np.pi/NP
        e = w['E'][i]; k = 1j*np.fft.fftfreq(NP, 1/NP)
        d = np.stack([np.fft.ifft(k*np.fft.fft(e[:, m])).real for m in (0, 1)], -1)
        J = e[:, 0]*d[:, 1] - e[:, 1]*d[:, 0]
        S = 0
        for gi, wi in zip(g, wt):
            _, a, b, _, H = F(TM*i/NT, gi*e[:, 0], gi*e[:, 1])
            S += wi*np.sum(-(H[0]*H[2] - H[1]**2)*(1 - a*a - b*b)**-1.5*gi*J)*2*np.pi/NP
        gb = max(gb, abs(lhs - 2*np.pi + S))
    N, X1 = w['N'], w['X1']
    print(f"R={w['R']:.2f}  |N.r|<={abs(eta(N, r)).max():.1e}  |r.r-1|<={abs(eta(r, r) - 1).max():.1e}  "
          f"|N.X_phi|<={abs(eta(N, X1)).max():.1e}  min X_phi^2={eta(X1, X1).min():.2e}  "
          f"|r.a - r.dlog(lapse)|<={abs(w['ra0'] - dl).max():.1e}  Gauss-Bonnet<={gb:.1e}  "
          f"kS in [{w['kS'].min():.2f},{w['kS'].max():.2f}]  r.a in [{w['ra'].min():.2f},{w['ra'].max():.2f}]")

# ---------- triangle meshes ----------
class Mesh:
    def __init__(s): s.v, s.f = [], []
    def add(s, v, f):
        n = sum(len(q) for q in s.v)
        s.v.append(np.asarray(v, float)); s.f.append(np.asarray(f) + n)
    def arrow(s, p, d, L, rad=.022, m=14):
        d = np.asarray(d, float)*L; l = np.linalg.norm(d); e = d/l
        u = np.cross(e, [1, 0, 0] if abs(e[0]) < .8 else [0, 1, 0]); u /= np.linalg.norm(u); q = np.cross(e, u)
        a = 2*np.pi*np.arange(m)/m; c = np.outer(np.cos(a), u) + np.outer(np.sin(a), q)
        hd = min(.16, .4*l)
        v = np.vstack([p + rad*c, p + e*(l - hd) + rad*c, p + e*(l - hd) + 2.7*rad*c, [p + d]])
        f = []
        for i in range(m):
            j = (i + 1) % m
            for k in (0, m): f += [[k + i, k + j, k + m + i], [k + j, k + m + j, k + m + i]]
            f.append([2*m + i, 2*m + j, 3*m])
        s.add(v, f); return p + d
    def cone(s, p, h, m=48):
        a = 2*np.pi*np.arange(m)/m
        s.add(np.vstack([[p], np.asarray(p) + h*np.stack([np.cos(a), np.sin(a), 1 + 0*a], -1)]),
              [[0, i + 1, (i + 1) % m + 1] for i in range(m)])
    def trace(s, col, op=1, **k):
        v, f = np.vstack(s.v), np.vstack(s.f)
        return dict(type='mesh3d', x=R4(v[:, 0]), y=R4(v[:, 1]), z=R4(v[:, 2]), i=f[:, 0].tolist(), j=f[:, 1].tolist(),
                    k=f[:, 2].tolist(), color=col, opacity=op, hoverinfo='skip', lighting=LIGHT, lightposition=LPOS, **k)

R4 = lambda a: np.round(np.asarray(a, float), 4).tolist()
LIGHT = dict(ambient=.55, diffuse=.75, specular=.25, roughness=.45, fresnel=.15)
LPOS = dict(x=4000, y=-6000, z=9000)
PUR, COR, AMB, BLU = '#7F77DD', '#D85A30', '#EF9F27', '#378ADD'

def surf(X, col=None, op=1, **k):
    d = dict(type='surface', x=R4(X[..., 0]), y=R4(X[..., 1]), z=R4(X[..., 2]), opacity=op, showscale=False,
             hoverinfo='skip', lighting=LIGHT, lightposition=LPOS, contours=dict(x=dict(highlight=False), y=dict(highlight=False), z=dict(highlight=False)))
    if col: d.update(colorscale=[[0, col], [1, col]], surfacecolor=np.zeros(X.shape[:2]).tolist(), cmin=0, cmax=1)
    d.update(k); return d

def lines(curves, col, w):
    P = np.vstack([np.vstack([c, [[np.nan]*3]]) for c in curves])
    q = lambda a: [None if np.isnan(v) else round(float(v), 4) for v in a]
    return dict(type='scatter3d', mode='lines', x=q(P[:, 0]), y=q(P[:, 1]), z=q(P[:, 2]), line=dict(color=col, width=w),
                hoverinfo='skip', showlegend=False)

close = lambda X: np.concatenate([X, X[..., :1, :]], axis=-2)

def scene1(R):
    w = wall(R); check(w)
    tr, X = [], w['X']
    def slice_(i, n=26):
        s = np.linspace(0, 1, n)[:, None]; e = close(w['E'][i])
        x, y = s*e[None, :, 0], s*e[None, :, 1]
        return np.stack([x, y, F(TM*i/NT, x, y)[0]], -1)
    for i in (0, NT//2, NT):
        S = slice_(i)
        tr.append(surf(S, PUR, .92))
        Z = S + np.array([0, 0, .004])
        tr.append(lines([Z[j] for j in range(5, 25, 5)] + [Z[:, j] for j in range(0, 128, 8)], '#4A429E', 1.5))
    for i in (NT//4, 3*NT//4): tr.append(surf(slice_(i, 16), PUR, .22))
    W = close(X[::4]); cl = lambda a: np.concatenate([a[::4], a[::4, :1]], 1)
    tot = w['kS'] + w['ra']
    col = {'tot': R4(cl(tot)), 'ra': R4(cl(w['ra'])), 'kS': R4(cl(w['kS']))}
    tr.append(surf(W, None, .5, surfacecolor=col['tot'], showscale=True, meta='wall', cmid=0,
              colorscale=[[0, '#185FA5'], [.25, '#85B7EB'], [.5, '#F3F1EC'], [.75, '#F0997B'], [1, '#993C1D']],
              colorbar=dict(thickness=14, len=.55, x=.98, y=.45, tickfont=dict(size=12), tickvals=[-1.5, -1, -.5, 0, .5, 1, 1.5], ticktext=['≤ -1.5', '-1', '-0.5', '0', '0.5', '1', '≥ 1.5'])))
    tr.append(lines([X[:, j] for j in range(0, NP, 8)], '#993C1D', 2))
    tr.append(lines([close(X[i]) for i in (0, NT//2, NT)], COR, 7))
    tr.append(lines([close(X[i]) for i in (NT//4, 3*NT//4)], COR, 3))
    A, B, C = Mesh(), Mesh(), Mesh(); lab = {}
    for i in (NT//4, NT//2, 3*NT//4):
        for j in range(4, NP, 16):
            A.arrow(X[i, j], w['N'][i, j], .36); B.arrow(X[i, j], w['r'][i, j], .36)
    J = int(NP*.86); i = NT//2
    C.cone(X[i, J], .5); lab['N'] = A.arrow(X[i, J], w['N'][i, J], .75, .03); lab['r'] = B.arrow(X[i, J], w['r'][i, J], .75, .03)
    for x0, y0 in ((.15, -.55), (-.75, .1), (.6, .7)):
        T, a, b, _, _ = F(TM, x0, y0); s = np.sqrt(1 - a*a - b*b)
        q = A.arrow([x0, y0, T], np.array([a, b, 1])/s, .6)
        if x0 < 0: C.cone([x0, y0, T], .42); lab['N2'] = q
    tr += [A.trace('#3C3489'), B.trace('#712B13'), C.trace(AMB, .38)]
    out = lambda i, ang: X[i, int(NP*ang)] + .3*np.array([np.cos(2*np.pi*ang), np.sin(2*np.pi*ang), 0])
    lab.update(Sf=out(NT, .04), Si=out(0, .04), St=out(NT//2, .04), B=out(int(.77*NT), .72))
    return dict(traces=tr, col=col, labels={k: R4(v) for k, v in lab.items()}), tot, w

def scene2():
    ph = np.linspace(np.pi*.05, np.pi*1.45, 90); T = np.linspace(0, 1.3, 30)[:, None]
    tr, lab = [], {}
    full = np.linspace(0, 2*np.pi, 121)
    def disc(T0, R): s = np.linspace(0, 1, 12)[:, None]; return np.stack([R*s*np.cos(full), R*s*np.sin(full), T0 + 0*s*full], -1)
    tr += [surf(disc(0, 1.), PUR, .95), surf(disc(1.3, 2.95), PUR, .22)]
    for k, (v, c, o) in enumerate(((0, COR, .95), (.6, COR, .6), (1., AMB, .7), (1.4, BLU, .55))):
        r = 1 + v*T
        tr.append(surf(np.stack([r*np.cos(ph), r*np.sin(ph), T + 0*ph], -1), c, o))
        rr = 1 + v*1.3
        tr.append(lines([np.stack([rr*np.cos(ph), rr*np.sin(ph), 1.3 + 0*ph], -1),
                         np.array([[np.cos(ph[0]), np.sin(ph[0]), 0], [rr*np.cos(ph[0]), rr*np.sin(ph[0]), 1.3]])],
                        {COR: '#993C1D', AMB: '#854F0B', BLU: '#0C447C'}[c], 5))
        lab[f'v{k}'] = [rr*np.cos(ph[0]), rr*np.sin(ph[0]) - .06, 1.3 + .13]
    a = ph[0]; p = np.array([np.cos(a), np.sin(a), 0]); C, A, B = Mesh(), Mesh(), Mesh()
    C.cone(p, .55); lab['n'] = B.arrow(p, [np.cos(a), np.sin(a), 0], .85, .024); lab['Nn'] = A.arrow(p, [0, 0, 1], .85, .024)
    tr += [C.trace(AMB, .3), A.trace('#3C3489'), B.trace('#712B13')]
    g = 1.75*np.pi
    lab.update(Sig0=[1.15*np.cos(g), 1.15*np.sin(g), 0], Sig1=[3.1*np.cos(g), 3.1*np.sin(g), 1.3])
    return dict(traces=tr, labels={k: R4(v) for k, v in lab.items()})
