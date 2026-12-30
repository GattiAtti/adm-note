// ds^2 = -N^2 dt^2 + t^2 (dchi^2 + sin^2 chi dOmega^2), N = 1 + b sin^2(chi/2), 1 <= t <= 2, one angle left out: each sheet is drawn as a cap of a sphere of radius t, up to chi = c, and time runs outwards.
const PI = Math.PI, TP = 2 * PI, lin = (a, b, n) => Array.from({length: n + 1}, (_, i) => a + (b - a) * i / n), T0 = 1, T1 = 2, P0 = -.15, P1 = TP - 1.85, ph = lin(P0, P1, 72), BL = [[0, '#185FA5'], [.25, '#85B7EB'], [.5, '#F3F1EC'], [.75, '#F0997B'], [1, '#993C1D']], CM = 4;
const at = (t, c, p) => [t * Math.sin(c) * Math.cos(p), t * Math.sin(c) * Math.sin(p), t * Math.cos(c)], cut = v => Math.max(-CM, Math.min(CM, v));
const surf = (g, val, op, more) => ({type: 'surface', x: g.map(r => r.map(p => p[0])), y: g.map(r => r.map(p => p[1])), z: g.map(r => r.map(p => p[2])), surfacecolor: val.map(v => ph.map(() => cut(v))), cmin: -CM, cmax: CM, colorscale: BL, opacity: op, ...more});
const line = (cs, color, width) => { const x = [], y = [], z = []; for (const c of cs) { for (const p of c) { x.push(p[0]); y.push(p[1]); z.push(p[2]) } x.push(null); y.push(null); z.push(null) } return {type: 'scatter3d', mode: 'lines', x, y, z, line: {color, width}} };
const arrow = (p, v, color) => ADMGL.solid({type: 'mesh3d', color, opacity: 1, a: [[...p, ...v, .03, .16]]}), f1 = x => (Math.abs(x) < .05 ? 0 : x).toFixed(1);
const simp = (f, a, b, n = 200) => { const h = (b - a) / n; let s = f(a) + f(b); for (let i = 1; i < n; i++) s += (i % 2 ? 4 : 2) * f(a + i * h); return s * h / 3 };
function frame({s, q, c, b}) {
  const e = s == 0 ? PI : c * PI / 180, N = x => 1 + b * Math.sin(x / 2) ** 2, dN = x => b * Math.sin(x) / 2, X = lin(0, e, 40), W = lin(T0, T1, 10), g = q == 0 ? 1 : q == 1 ? -1 : 0;
  // per unit of area: 2 eps K_out on the sheets (K = 3/(t N)), and 2(k_S + r.a), -2 r.a, 2 k_S on the wall (k_S = 2 cot(chi)/t, r.a = N'/(t N))
  const sheet = (t, sg) => X.map(x => -sg * g * 6 / (t * N(x))), wall = t => (q == 1 ? 0 : 4 * Math.cos(e) / Math.sin(e) / t) + g * 2 * dN(e) / (t * N(e)), cap = t => X.map(x => ph.map(p => at(t, x, p)));
  const T = [surf(cap(T1), sheet(T1, 1), .8, {bar: [[-4, '≤ −4'], [-2, '−2'], [0, '0'], [2, '2'], [4, '≥ 4']]}), surf(cap(T0), sheet(T0, -1), 1)], E = [P0, P1], L = {};
  T.push(line([...E.flatMap(p => [T0, T1].map(t => X.map(x => at(t, x, p))))], '#4A429E', 4), line([1.25, 1.5, 1.75].flatMap(t => E.map(p => X.map(x => at(t, x, p)))), '#B9B5EA', 2));
  const lab = (k, p, t, d) => L[k] = {p, t, d}, x0 = Math.min(.42 * e, 1.1), rad = (x, p, l) => at(l, x, p), pf = at(T1, x0, P0), pi = at(T0, x0, P0), vi = rad(x0, P0, -.5), vf = rad(x0, P0, .55);
  T.push(arrow(pf, vf, '#3C3489'), arrow(pi, vi, '#3C3489')); lab('nf', pf.map((u, i) => u + vf[i]), tex`\cn{N^\alpha}`, [16, -10]); lab('ni', pi.map((u, i) => u + vi[i]), tex`-\cn{N^\alpha}`, [-22, 8]);
  lab('Sf', at(T1, .75 * e, s ? 2.4 : 3.2), tex`\Sigma_f`, [-16, -10]); lab('Si', at(T0, s ? .75 * e : 1.9, P1), tex`\Sigma_i`, [-16, 6]);
  if (s == 1) { T.push(surf(W.map(t => ph.map(p => at(t, e, p))), W.map(wall), .95), line([T0, T1].map(t => ph.map(p => at(t, e, p))), '#712B13', 5)); const p = at(1.5, e, P0), v = [Math.cos(e) * Math.cos(P0), Math.cos(e) * Math.sin(P0), -Math.sin(e)].map(u => .55 * u); T.push(arrow(p, v, '#712B13')); lab('r', p.map((u, i) => u + v[i]), tex`r^\alpha`, [16, 8]); lab('B', at(1.6, e, 3.6), tex`B`, [0, 0]) }
  // integrals over the full spheres:  2 int sqrt(h) K = 24 pi t^2 int sin^2/N dchi;  int t dt = 3/2 on the wall
  const J = 24 * PI * simp(x => Math.sin(x) ** 2 / N(x), 0, e), Sf = -g * J * T1 ** 2, Si = g * J * T0 ** 2, k = 12 * PI * 2 * N(e) * Math.sin(e) * Math.cos(e), a = 12 * PI * dN(e) * Math.sin(e) ** 2, B = s == 0 ? 0 : (q == 1 ? 0 : k) + g * a;
  const num = [[tex`\text{on }\Sigma_f`, f1(Sf)], [tex`\text{on }\Sigma_i`, f1(Si)]]; if (s == 1) num.push([tex`\text{on }B`, f1(B)]); num.push([tex`\text{together}`, f1(Sf + Si + B)]);
  return {traces: T, labels: L, num} }
return {small: true, cam: [.95, -1.55, .55], sample: [{s: 0}, {s: 1, c: 70}], box: [[-2.1, 2.5], [-2.1, 2.1], [-2.1, 2.6]], frame, controls: [
  {id: 's', kind: 'choice', label: txt`Sheets`, values: [txt`closed`, txt`with an edge`], init: 0},
  {id: 'q', kind: 'choice', label: txt`Boundary term`, values: [txt`$S_{GHY}$`, txt`$S_{GC}$`, txt`both`], init: 0},
  {id: 'b', kind: 'range', label: txt`Growth of $\cn{N}$ away from the pole`, min: 0, max: 2, step: .1, init: 1, digits: 1},
  {id: 'c', kind: 'range', label: txt`Edge at the angle $\chi$ in degrees`, min: 30, max: 170, step: 5, init: 70, digits: 0, only: {s: [1]}}]};
