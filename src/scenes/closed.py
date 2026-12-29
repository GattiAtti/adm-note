# Rotatable 3D examples: compact / non-compact against boundary / no boundary.  Drawings only, no computed result.
import numpy as np
from . import wallgeo as S
R4, surf, lines, Mesh = S.R4, S.surf, S.lines, S.Mesh
PUR, COR, AMB, DARK, LIN = '#7F77DD', '#D85A30', '#EF9F27', '#3C3489', '#4A429E'
cs, sn, pi = np.cos, np.sin, np.pi
dome = lambda x, y: np.stack([x, y, .75*(1 - x*x - y*y) + .12*sn(2.5*x)*cs(2*y)], -1)
wavy = lambda x, y: np.stack([x, y, .2*sn(1.6*x + .4)*cs(1.3*y)], -1)
sph = lambda az, el: np.stack([cs(el)*cs(az), cs(el)*sn(az), sn(el)], -1)
tor = lambda u, v: np.stack([(1 + .42*cs(v))*cs(u), (1 + .42*cs(v))*sn(u), .42*sn(v)], -1)
UP = np.array([0, 0, .015])

def dots(P, col, size, sym='circle'):
    P = np.atleast_2d(P)
    return dict(type='scatter3d', mode='markers', x=R4(P[:, 0]), y=R4(P[:, 1]), z=R4(P[:, 2]), hoverinfo='skip', showlegend=False,
                marker=dict(size=size, color=col, symbol=sym, line=dict(width=0)))
def patch(X): return surf(X, AMB, 1., lighting=dict(ambient=.95, diffuse=.1, specular=0, roughness=1, fresnel=0))
def disc(f, x0, y0, eps, a0=0, a1=2*pi, rmax=None):
    a = np.linspace(a0, a1, 61)[None]; s = np.linspace(0, 1, 9)[:, None]
    r = np.full_like(a, eps) if rmax is None else np.minimum(eps, rmax(a))
    x, y = x0 + s*r*cs(a), y0 + s*r*sn(a); return f(x, y) + 2*UP
def seq(f, n=14): return np.array([f(k) for k in range(1, n + 1)])
def grid(G, a, b): return lines([G[i]*1.002 for i in range(0, G.shape[0], a)] + [G[:, j]*1.002 for j in range(0, G.shape[1], b)], LIN, 1.5)
n = np.arange

def sphere():
    A, E = np.meshgrid(np.linspace(0, 2*pi, 73), np.linspace(-pi/2, pi/2, 37), indexing='ij'); G = sph(A, E)
    a = np.linspace(0, 2*pi, 61)[None]; s = np.linspace(0, .3, 9)[:, None]; a0, e0 = -1.45, -.1
    e1, e2, e3 = sph(a0, e0), np.array([-sn(a0), cs(a0), 0]), sph(a0, e0 + pi/2)
    P = 1.012*(cs(s)[..., None]*e1 + sn(s)[..., None]*(cs(a)[..., None]*e2 + sn(a)[..., None]*e3))
    f = lambda k: 1.02*sph(-.35 + 1.5/k*cs(1.1*k), .35 + .7/k*sn(1.3*k + .4))
    return [surf(G, PUR, .8), grid(G, 6, 6), patch(P), dots(1.02*e1, '#222222', 5), dots(seq(f, 24), DARK, 4), dots(1.02*sph(-.35, .35), '#B3261E', 7)], \
        dict(p=1.02*e1, lim=1.02*sph(-.35, .35))
def torus():
    U, V = np.meshgrid(np.linspace(0, 2*pi, 97), np.linspace(0, 2*pi, 41), indexing='ij'); G = tor(U, V)
    a = np.linspace(0, 2*pi, 61)[None]; s = np.linspace(0, .24, 9)[:, None]; u0, v0 = -1.5, .5
    P = tor(u0 + s*cs(a)/1.37, v0 + s*sn(a)/.42) + np.array([0, -.012, .012])
    f = lambda k: tor(-.35 + 1.3/k*cs(1.1*k), .8 + 1.2/k*sn(1.3*k)) + UP
    L = tor(np.array(-.35), np.array(.8)) + UP; p = tor(np.array(u0), np.array(v0)) + UP
    return [surf(G, PUR, .85), lines([G[i] for i in range(0, 97, 6)] + [G[:, j] for j in range(0, 41, 5)], LIN, 1.5), patch(P), dots(p, '#222222', 5), dots(seq(f, 24), DARK, 4), dots(L, '#B3261E', 7)], dict(p=p, lim=L)
def domes(closed):
    A, Rr = np.meshgrid(np.linspace(0, 2*pi, 97), np.linspace(0, 1, 25), indexing='ij'); G = dome(Rr*cs(A), Rr*sn(A))
    rim = dome(cs(np.linspace(0, 2*pi, 181)), sn(np.linspace(0, 2*pi, 181)))
    tr = [surf(G, PUR, .9), lines([G[i] + UP/3 for i in range(0, 97, 8)] + [G[:, j] + UP/3 for j in range(4, 24, 4)], LIN, 1.5)]
    aL = -.45; L = dome(cs(aL), sn(aL)) + UP
    f = lambda k: dome((1 - .85/k)*cs(aL + .9/k), (1 - .85/k)*sn(aL + .9/k)) + UP
    if closed:
        a0 = -1.5; x0, y0 = cs(a0), sn(a0); inn = a0 + pi
        P = disc(dome, x0, y0, .3, inn - pi/2 + 1e-9, inn + pi/2 - 1e-9, lambda a: 2*cs(a - inn)); p = dome(x0, y0) + UP
        tr += [lines([rim], COR, 9), patch(P)]; lab = dict(p=p, lim=L, bd=dome(cs(3.9), sn(3.9)))
    else:
        x0, y0 = .82*cs(-1.5), .82*sn(-1.5); P = disc(dome, x0, y0, .15); p = dome(x0, y0) + UP
        d = lines([rim], '#888888', 4); d['line']['dash'] = 'dash'; tr += [d, patch(P)]; lab = dict(p=p, nolim=L)
    return tr + [dots(p, '#222222', 5), dots(seq(f, 24), DARK, 4), dots(L, '#B3261E', 7 if closed else 8, 'circle' if closed else 'circle-open')], lab
def planes(half):
    M = 2.6; A, Rr = np.meshgrid(np.linspace(-pi/2 if half else 0, pi/2 if half else 2*pi, 97), np.linspace(0, M, 60), indexing='ij')
    x, y = Rr*cs(A), Rr*sn(A); G = wavy(x, y)
    fade = surf(G, None, .95, surfacecolor=R4(np.clip((Rr - 1.2)/(M - 1.3), 0, 1)), cmin=0, cmax=1, colorscale=[[0, PUR], [.5, '#C5C1F0'], [1, '#FFFFFF']])
    fade['lighting'] = dict(ambient=.95, diffuse=.15, specular=0, roughness=1, fresnel=0)
    tr = [fade]; u = np.linspace(-1.7, 1.7, 60)
    for c in np.arange(-1.6, 1.7, .4):
        w = np.sqrt(max(0, 1.95**2 - c*c)); g = np.linspace(-w, w, 60); tr.append(lines([wavy(c + 0*g, g) + UP/2] if (c >= 0 or not half) else [wavy(0*g[:2], g[:2])], '#8B84D6', 1.5))
        g = np.linspace(0 if half else -w, w, 60); tr.append(lines([wavy(g, c + 0*g) + UP/2], '#8B84D6', 1.5))
    ang = -.35; f = lambda k: wavy(.33*k*cs(ang), .33*k*sn(ang)) + UP
    Q = seq(f, 7); m = Mesh(); d = np.array([cs(ang), sn(ang), 0]); tip = m.arrow(Q[-1] + .12*d, d, .5, .02)
    if half:
        p0 = (0., -.75); P = disc(wavy, *p0, .32, -pi/2, pi/2); g = np.linspace(-M, M, 80)
        tr += [lines([wavy(0*g, g)], COR, 9), patch(P)]; p = wavy(*map(np.array, p0)) + UP; lab = dict(p=p, esc=tip, bd=wavy(np.array(0.), np.array(1.5)))
    else:
        p0 = (-.35, -.85); tr.append(patch(disc(wavy, *p0, .32))); p = wavy(*map(np.array, p0)) + 3*UP; lab = dict(p=p, esc=tip)
    return tr + [dots(p, '#222222', 5), dots(Q, DARK, 4.5), m.trace(DARK)], lab
