# Every precomputed scene of the note: name -> function returning {controls, cam, frames}.
# Frames are listed with the last control running fastest.  Scenes computed in the browser are the .js files next to this one.
import numpy as np
from . import adm, admgeo, closed, data, flat, wallgeo as W
SHIFT = dict(id='c', kind='range', label='Shift', values=['zero', 'moderate', 'strong', 'longer than the lapse'], init=2)
def shifted(fn, cam=None, init=2): return lambda: dict(controls=[dict(SHIFT, init=init)], cam=cam, frames=[fn(c) for c in adm.CS])
def single(fn, cam=None): return lambda: dict(controls=[], cam=cam, frames=[fn(0)])
def choice(fn, id, label, values, init=0, cam=None, kind='range', **k): return lambda: dict(controls=[dict(id=id, kind=kind, label=label, values=values, init=init)], cam=cam, frames=[fn(j) for j in range(len(values))], **k)

def bend():                                                              # stream of normals and of d/dt through curved sheets
    c = 1.; s = adm.Scene(); tr = []; ts = (0, .85, 1.7, 2.55); u = np.linspace(-1.9, 1.9, 45); X, Y = np.meshgrid(u, u, indexing='ij'); m = 1.
    for k, t in enumerate(ts):
        G = admgeo.lift(t, np.array([X, Y])); s.add(W.surf(G, None, .72, surfacecolor=W.R4(admgeo.trK(t, X, Y)), cmin=-m, cmax=m, showscale=k == 0,
            colorscale=[[0, '#185FA5'], [.25, '#85B7EB'], [.5, '#F3F1EC'], [.75, '#F0997B'], [1, '#993C1D']], colorbar=dict(thickness=12, len=.5, x=.97, y=.45, tickfont=dict(size=13, family='LM, serif'), tickvals=[-1, -.5, 0, .5, 1], ticktext=['≤ −1', '−0.5', '0', '0.5', '≥ 1'])))
        s.add(W.lines([G[0], G[-1], G[:, 0], G[:, -1]], adm.GR, 4)); s.L(f'S{k}', G[-1, 12], r'\Sigma_{t_%d}' % k, 24, 10)
    for a in (-.95, 0, .85):
        for b in (-.95, 0, .85):
            P = admgeo.flow(np.array([a, b]), 0, 2.55, 0, 90); q = np.array([admgeo.lift(2.55*i/90, v) for i, v in enumerate(P)]); s.path(np.vstack([q, q[-1] + .3*(q[-1] - q[-9])/np.linalg.norm(q[-1] - q[-9])]), adm.NOR, .022, 6)
            if (a, b) == (.85, -.95): s.L('n', q[-1], r'\cn{N^\alpha}', -24, -16)
    return s.out()

def wall():
    R = [1.4, 1.7, 2.0, 2.4, 2.8, 3.2]; fr = []
    for r in R:
        s, tot, w = W.scene1(r)
        for t in s['traces']:
            if t.get('meta') == 'wall': t.pop('cmid'); t.update(cmin=-1.5, cmax=1.5); t['colorbar'].update(tickfont=dict(size=13, family='LM, serif'), ticktext=['≤ −1.5', '−1', '−0.5', '0', '0.5', '1', '≥ 1.5'])
        T = dict(N=(r'\cn{N^\alpha}', [-14, -14]), N2=(r'\cn{N^\alpha}', [0, -14]), r=(r'r^\alpha', [14, 14]), Sf=(r'\Sigma_f', [0, 0]), Si=(r'\Sigma_i', [0, 0]), St=(r'S_t=\partial\Sigma_t', [0, 0]), B=('B', [0, 0]))
        fr.append(dict(traces=s['traces'], labels={k: dict(p=v, t=T[k][0], d=T[k][1]) for k, v in s['labels'].items()}, colours=[s['col']['tot'], s['col']['ra'], s['col']['kS']], num=[]))
    return dict(cam=[1.15, -1.35, .68], frames=fr, controls=[dict(id='R', kind='range', label='Size of the wall', values=['%.1f' % r for r in R], init=2),
        dict(id='q', kind='choice', label='Colour', values=[r'$\nabla_\alpha r^\alpha$', r'$r_\alpha N^\beta\nabla_\beta N^\alpha$', r'$k_S$'], init=0, target='wall', prop='colour'), dict(id='hide', kind='check', label='Hide the wall', init=0, target='wall', prop='hide')], refit=1)
def speeds():
    s = W.scene2(); T = dict(v0=r'\nu=0', v1=r'0<\nu<N', v2=r'\nu=N', v3=r'\nu>N', n=r'n^\alpha', Nn=r'\cn{N^\alpha}', Sig0=r'\Sigma_i', Sig1=r'\Sigma_f')
    return dict(controls=[], cam=[1.35, -1.0, .8], frames=[dict(traces=s['traces'], labels={k: dict(p=v, t=T[k], d=dict(n=[14, 14], Nn=[-14, -14]).get(k, [0, 0])) for k, v in s['labels'].items()}, num=[])])
def spaces():
    L = [('sphere', closed.sphere, (), [1.0, -1.35, .55], '$S^2$'), ('torus', closed.torus, (), [.85, -1.15, .8], '$T^2$'), ('disc', closed.domes, (True,), [.85, -1.25, .6], r'$\bar D^2$'),
         ('open', closed.domes, (False,), [.85, -1.25, .6], '$D^2$'), ('plane', closed.planes, (False,), [1.0, -1.95, 1.35], r'$\mathbb R^2$'), ('half', closed.planes, (True,), [.8, -2.0, 1.4], r'$\mathbb H^2$')]
    T = dict(p=('p', [0, 24]), lim=(r'\lim x_n', [34, -18]), nolim=(r'\text{limit missing}', [52, -16]), esc=(r'x_n\to\infty', [6, 20]), bd=(r'\partial\Sigma', [-26, 0])); fr = []
    for _, fn, a, cam, _t in L: tr, lab = fn(*a); fr.append(dict(traces=tr, cam=cam, num=[], labels={k: dict(p=W.R4(v), t=T[k][0], d=T[k][1]) for k, v in lab.items()}))
    return dict(controls=[dict(id='s', kind='choice', label='Space', values=[q[4] for q in L], init=0, refit=1)], frames=fr, refit=1)

RAD = ['%.1f' % t for t in flat.RT]
SCENES = dict(
    slices=single(adm.s_slices), spheres=choice(flat.s_spheres, 't', 'Radius $t$', RAD, 1, [1.2, -1.45, .55]), cylinders=choice(flat.s_cyl, 't', 'Radius $t$', RAD, 1, [1.2, -1.45, .75]),
    embed=shifted(adm.s_embed, [1.35, -1.5, .45]), curves=shifted(adm.s_curves), full=shifted(adm.s_full, [1.15, -1.5, .75]),
    shift=shifted(adm.s_shift), rotating=choice(flat.s_rotating, 'w', r'Angular velocity $\Omega$', ['%.2f' % w for w in flat.OMS], 2), wedge=choice(flat.s_wedge, 'y', 'Position $y^1$', ['%.1f' % y for y in flat.WY], 1, [1.0, -1.5, .5]),
    line=shifted(adm.s_line), comp=shifted(adm.s_comp), inverse=shifted(adm.s_inverse, [1.25, -1.35, .55]), volume=shifted(adm.s_volume),
    normals=single(adm.s_normals, [2.0, -.35, .4]), bend=lambda: dict(controls=[], cam=[1.2, -1.5, .5], frames=[bend()]), curv=shifted(adm.s_curv), lie=shifted(adm.s_lie), hyperboloids=choice(flat.s_hyper, 't', 'Proper time $t$', RAD, 1, [1.1, -1.5, .75]),
    curved=lambda: dict(controls=[dict(id='h', kind='range', label='Height of the hill', values=['%.2f' % h for h in flat.HILL], init=2), dict(id='q', kind='choice', label='Point', values=['top', 'slope', 'foot'], init=1)], cam=None, frames=[flat.s_curved(j, q) for j in range(3) for q in range(3)]),
    initial=lambda: dict(controls=[dict(id='s', kind='choice', label='Show', values=['the sheet', '$h_{ab}$', '$K_{ab}$', 'a little later'], init=1)], cam=[1.15, -1.45, .95], frames=[data.s_initial(j) for j in range(4)]),
    wavedata=lambda: dict(controls=[dict(id='A', kind='range', label='Wave strength', values=['%.1f' % a for a in data.AMPS], init=1), dict(id='s', kind='choice', label='Show', values=[r'$\psi$', r'$\hat\Pi$', '$e^{u}$', '$K_{ij}$'], init=0)], cam=[.9, -1.5, 1.05], frames=[data.s_waves(i, j) for i in range(3) for j in range(4)]),
    spaces=spaces, wall=wall, speeds=speeds)
