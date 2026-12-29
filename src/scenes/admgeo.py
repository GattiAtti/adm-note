# The curved 2+1 dimensional space-time used in the main figures: slices, lapse, shift, induced metric, extrinsic curvature.
# Metric g = Om^2 (-dT^2+dx^2+dy^2); slices T = F(t,x,y).  Chart on each slice: (x,y).  ADM coordinates y^a are
# carried by d/dt = N n + beta, with beta the shift.  Vectors are ordered (x, y, T).
import numpy as np
try: from . import wallgeo as S
except ImportError: import wallgeo as S
F, dlnOm, R4, surf, lines, Mesh = S.F, S.dlnOm, S.R4, S.surf, S.lines, S.Mesh

T0, DT = .5, 1.25
beta = lambda c, x, y: c*np.array([.5 - .12*y, .38 + .12*x])

def geo(t, x, y):
    T, a, b, Ft, H = F(t, x, y); s = np.sqrt(1 - a*a - b*b); Om, ox, oy = dlnOm(x, y)
    return dict(T=T, p=np.array([a, b]), Ft=Ft, H=H, s=s, Om=Om, o=np.array([ox, oy]), n=np.array([a/s, b/s, 1/s]), lapse=Om*Ft/s)
def vel(t, z, c):
    g = geo(t, *z); return g['p']*g['Ft']/g['s']**2 + (beta(c, *z) if c else 0)
def flow(z, t0, t1, c, n=80):
    h, z, out = (t1 - t0)/n, np.array(z, float), []
    out.append(z)
    for i in range(n):
        t = t0 + i*h
        k1 = vel(t, z, c); k2 = vel(t + h/2, z + h/2*k1, c); k3 = vel(t + h/2, z + h/2*k2, c); k4 = vel(t + h, z + h*k3, c)
        z = z + h/6*(k1 + 2*k2 + 2*k3 + k4); out.append(z)
    return np.array(out)
lift = lambda t, z: np.stack([z[0], z[1], F(t, z[0], z[1])[0]], -1)

def hmet(t, x, y):                      # induced metric in the chart (x,y)
    g = geo(t, x, y); a, b = g['p']
    return g['Om']**2*np.array([[1 - a*a, -a*b], [-a*b, 1 - b*b]])
def Kab(t, x, y):                       # K_ab = E_a E_b nabla N
    g = geo(t, x, y); H = g['H']; dn = (g['p']*g['o']).sum(0)/g['s']
    return g['Om']*np.array([[H[0], H[1]], [H[1], H[2]]])/g['s'] + hmet(t, x, y)*dn/g['Om']
def trK(t, x, y):
    h, K = hmet(t, x, y), Kab(t, x, y); d = h[0, 0]*h[1, 1] - h[0, 1]**2
    return (h[1, 1]*K[0, 0] - 2*h[0, 1]*K[0, 1] + h[0, 0]*K[1, 1])/d

def checks():
    rng = np.random.default_rng(1); e = 1e-4; m1 = m2 = m3 = 0; ratio = 0
    sh = lambda t, z: -geo(t, *z)['p']*geo(t, *z)['Ft']/geo(t, *z)['s']**2          # shift of the chart lines x,y = const
    for _ in range(200):
        t = rng.uniform(.1, 2.5); z = rng.uniform(-1.5, 1.5, 2); g = geo(t, *z)
        hd = (hmet(t + e, *z) - hmet(t - e, *z))/(2*e)
        dh = [(hmet(t, *(z + e*np.eye(2)[k])) - hmet(t, *(z - e*np.eye(2)[k])))/(2*e) for k in (0, 1)]
        dS = [(sh(t, z + e*np.eye(2)[k]) - sh(t, z - e*np.eye(2)[k]))/(2*e) for k in (0, 1)]
        h, b = hmet(t, *z), sh(t, z)
        L = np.array([[sum(b[k]*dh[k][i, j] for k in (0, 1)) + h[:, j]@dS[i] + h[i]@dS[j] for j in (0, 1)] for i in (0, 1)])
        m1 = max(m1, abs((hd - L)/(2*g['lapse']) - Kab(t, *z)).max())               # Blau (21.26)
        c = rng.uniform(0, 1); zz = flow(z, t, t + e, c, 1)[-1]; zm = flow(z, t, t - e, c, 1)[-1]
        V = (lift(t + e, zz) - lift(t - e, zm))/(2*e); B = beta(c, *z)
        E = np.array([[1, 0, g['p'][0]], [0, 1, g['p'][1]]])
        m2 = max(m2, abs(V - g['lapse']*g['n']/g['Om'] - B@E).max())                # Blau (21.16)
        gtt = g['Om']**2*(V[0]**2 + V[1]**2 - V[2]**2)
        m3 = max(m3, abs(gtt - (-g['lapse']**2 + B@h@B)))                            # Blau (21.20)
        ratio = max(ratio, np.sqrt(beta(1, *z)@h@beta(1, *z))/g['lapse'])
    print(f'200 points: K_ab from (21.26): {m1:.1e};  d_t = N n + shift (21.16): {m2:.1e};  g_tt (21.20): {m3:.1e};  max |shift|/lapse at c=1: {ratio:.2f}')

PUR, COR, AMB, TEAL, DARK = '#7F77DD', '#D85A30', '#EF9F27', '#0F6E56', '#3C3489'
def curve(c, mesh, w, col, rad=.03):
    d = c[-1] - c[0]; L = np.linalg.norm(d); k = max(0, len(c) - 1 - max(2, int(len(c)*min(.6, .25/L))))
    v = c[-1] - c[k]; mesh.arrow(c[k], v/np.linalg.norm(v), np.linalg.norm(v), rad)
    return lines([c[:k + 1]], col, w)
if __name__ == '__main__': checks()
