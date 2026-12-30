// The wall r = R in Schwarzschild space-time, m = 1, one angle left out.  Height is the proper time of static observers.
const DT = 5, NS = 8, dt = DT / NS, TP = 2 * Math.PI, lapse = r => Math.sqrt(Math.max(0, 1 - 2 / r)), pt = (r, a, t, o = 0) => [(r + o) * Math.cos(a), (r + o) * Math.sin(a), lapse(r) * t], lin = (a, b, n) => Array.from({length: n + 1}, (_, i) => a + (b - a) * i / n);
const surf = (g, col, op) => ({type: 'surface', x: g.map(r => r.map(p => p[0])), y: g.map(r => r.map(p => p[1])), z: g.map(r => r.map(p => p[2])), flat: 1, cmin: 0, cmax: 1, colorscale: [[0, col], [1, col]], opacity: op});
const line = (cs, color, width) => { const x = [], y = [], z = []; for (const c of cs) { for (const p of c) { x.push(p[0]); y.push(p[1]); z.push(p[2]) } x.push(null); y.push(null); z.push(null) } return {type: 'scatter3d', mode: 'lines', x, y, z, line: {color, width}} };
function arrow(p, q, color, rad = .035) {
  const d = q.map((a, k) => a - p[k]), l = Math.hypot(...d), e = d.map(a => a / l), h = Math.abs(e[2]) < .8 ? [0, 0, 1] : [1, 0, 0], cr = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]; let u = cr(e, h); const n = Math.hypot(...u); u = u.map(a => a / n); const w = cr(e, u), hd = Math.min(.22, .45 * l), V = [], F = [], m = 14;
  for (const [s, r] of [[0, rad], [l - hd, rad], [l - hd, 2.8 * rad]]) for (let i = 0; i < m; i++) { const a = TP * i / m; V.push(p.map((b, k) => b + s * e[k] + r * (Math.cos(a) * u[k] + Math.sin(a) * w[k]))) } V.push(q);
  for (let i = 0; i < m; i++) { const j = (i + 1) % m; for (const k of [0, m]) F.push([k + i, k + j, k + m + i], [k + j, k + m + j, k + m + i]); F.push([2 * m + i, 2 * m + j, 3 * m]) }
  return {type: 'mesh3d', x: V.map(a => a[0]), y: V.map(a => a[1]), z: V.map(a => a[2]), i: F.map(a => a[0]), j: F.map(a => a[1]), k: F.map(a => a[2]), color, opacity: 1} }
const PH = lin(0, TP, 96), slice = (R, t) => lin(0, 1, 18).map(u => PH.map(a => pt(2 + (R - 2) * u * u, a, t))), wall = (R, a, b, o = 0) => lin(a, b, 4).map(t => PH.map(p => pt(R, p, t, o))), ring = (R, t, o = .01) => PH.map(a => pt(R, a, t, o)), n2 = x => x.toFixed(2);
function frame({R, st, ns, rot}) {
  const T = [], L = {}, lab = (k, p, t, x = 0, y = 0) => L[k] = {p, t, d: [x, y]}, N = lapse(R), a0 = -1.12, da = TP / 20, t0 = 4 * dt, t1 = t0 + dt, Pi = Math.PI;
  T.push(surf(slice(R, 0), '#7F77DD', .95), surf(slice(R, DT), '#7F77DD', st == 0 ? .75 : .4)); if (st == 0) for (const q of [.25, .5, .75]) T.push(surf(slice(R, DT * q), '#7F77DD', .22));
  T.push(line([ring(2.0001, 0, 0)], '#111111', 8), line([ring(R, 0), ring(R, DT)], '#993C1D', 6), surf(wall(R, 0, DT), '#D85A30', st == 0 ? .4 : .2));
  lab('Si', pt(R, .35, 0, .35), tex`\Sigma_i`, 4, 8); lab('Sf', pt(R, .35, DT, .35), tex`\Sigma_f`, 4, -4);
  if (st == 0) { T.push(line(lin(1, NS - 1, NS - 2).map(k => ring(R, k * dt)), '#D85A30', 2)); lab('B', pt(R, -1.75, DT * .62, .1), tex`B`); lab('hor', [0, 0, 0], tex`r=2m,\ N=0`);
    const p = pt(R, -.62, DT * .5), q = [p[0] + .8 * Math.cos(-.62), p[1] + .8 * Math.sin(-.62), p[2]], u = [p[0], p[1], p[2] + .8]; T.push(arrow(p, q, '#712B13'), arrow(p, u, '#3C3489')); lab('nr', q, tex`r^\alpha`, 14, 14); lab('nN', u, tex`\cn{N^\alpha}`, 18, -8) }
  if (st == 1) { const s = rot ? .42 : 0, g = lin(0, 1, 6).map(q => lin(0, 1, 8).map(w => pt(R, a0 + da * w + s * q, t0 + dt * q, .04)));
    T.push({...surf(wall(R, t0, t1, .02), '#FAC775', .55), swell: 1.1}, line([ring(R, t0, .03), ring(R, t1, .03)], '#993C1D', 3), surf(g, '#EF9F27', 1), line([[...g[0], ...g.map(r => r[8]), ...g[6].slice().reverse(), ...g.map(r => r[0]).reverse()]], '#633806', 5));
    T.push(line([lin(0, 1, 8).map(w => pt(R, a0 + da * w, t0, .1))], '#444444', 10), arrow(pt(R, a0, t0, .12), pt(R, a0, t1, .12), '#3C3489')); lab('lap', pt(R, a0, t0 + dt / 2, .12), tex`\cn{N\,dt}`, -38, 0); lab('wid', pt(R, a0 + da / 2, t0, .12), tex`\sqrt s\,d^2x`, 0, 28);
    if (rot) { T.push(line([lin(0, 1, 8).map(w => pt(R, a0 + s * w, t1, .12))], '#0F6E56', 10), arrow(pt(R, a0, t0, .14), pt(R, a0 + s, t1, .14), '#D85A30', .028)); lab('sh', pt(R, a0 + s / 2, t1, .12), tex`\cs{N^a dt}`, 0, -24) } }
  if (st == 2) { for (let k = 0; k < ns; k++) T.push(surf(wall(R, k * dt, (k + 1) * dt, .03), k % 2 ? '#EF9F27' : '#FAC775', 1)); if (ns) T.push(line(lin(0, ns, ns).map(k => ring(R, k * dt, .05)), '#633806', 3)) }
  const num = [[tex`\cn{N}=\sqrt{1-2m/R}\,`, n2(N)]];
  if (st == 0) num.push([tex`\text{height }N\Delta t/m`, n2(N * DT)], [tex`4\pi R^2/m^2`, n2(4 * Pi * R * R)]);
  if (st == 1) num.push([tex`\text{base}/m`, n2(da * R)], [tex`\text{height}/m`, n2(N * dt)], [tex`\text{area of the tile}/m^2`, n2(da * R * N * dt)]);
  if (st == 2) num.push([tex`m\,k_S`, n2(2 * N / R)], [tex`2\int_B\sqrt{h_B}\,k_S/m^2`, n2(16 * Pi * (R - 2) * dt * ns)], [tex`E(R)\,G_N/m`, (R * (1 - N)).toFixed(3)]);
  return {traces: T, labels: L, num} }
return {small: true, cam: [.84, -1.5, .68], sample: [{R: 5, st: 0}], box: [[-5.9, 5.9], [-5.9, 5.9], [-.1, 4.5]], frame, controls: [
  {id: 'st', kind: 'choice', label: txt`Show`, values: [txt`the wall`, txt`one tile`, txt`the sum`], init: 1},
  {id: 'R', kind: 'range', label: txt`Position $R/m$`, min: 2.1, max: 5, step: .1, init: 4, digits: 1},
  {id: 'rot', kind: 'check', label: txt`Rotating labels (with shift)`, init: 0, only: {st: [1]}},
  {id: 'ns', kind: 'range', label: txt`Strips added`, min: 0, max: 8, step: 1, init: 8, digits: 0, only: {st: [2]}}]};
