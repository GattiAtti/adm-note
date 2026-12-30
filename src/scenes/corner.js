// Flat 2+1 space-time, sheets T = const, circular wall r = R(T) whose rapidity eta runs linearly from its value on the lower sheet to that on the upper one: dR/dT = tanh(eta).
const TP = 2 * Math.PI, lin = (a, b, n) => Array.from({length: n + 1}, (_, i) => a + (b - a) * i / n), H = 1.5, R0 = 1.5, NT = 60, ph = lin(0, 1.6 * Math.PI, 72), A0 = 0;
const surf = (g, col, op) => ({type: 'surface', x: g.map(r => r.map(p => p[0])), y: g.map(r => r.map(p => p[1])), z: g.map(r => r.map(p => p[2])), flat: 1, cmin: 0, cmax: 1, colorscale: [[0, col], [1, col]], opacity: op});
const line = (cs, color, width) => { const x = [], y = [], z = []; for (const c of cs) { for (const p of c) { x.push(p[0]); y.push(p[1]); z.push(p[2]) } x.push(null); y.push(null); z.push(null) } return {type: 'scatter3d', mode: 'lines', x, y, z, line: {color, width}} };
function arrow(p, d, color, rad = .024) { const l = Math.hypot(...d), e = d.map(a => a / l), c = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]], u = [0, 1, 0], w = c(e, u), V = [], F = [], m = 14, h = Math.min(.16, .4 * l);
  for (const [s, r] of [[0, rad], [l - h, rad], [l - h, 2.8 * rad]]) for (let i = 0; i < m; i++) { const a = TP * i / m; V.push(p.map((b, k) => b + s * e[k] + r * (Math.cos(a) * u[k] + Math.sin(a) * w[k]))) } V.push(p.map((b, k) => b + d[k]));
  for (let i = 0; i < m; i++) { const j = (i + 1) % m; for (const k of [0, m]) F.push([k + i, k + j, k + m + i], [k + j, k + m + j, k + m + i]); F.push([2 * m + i, 2 * m + j, 3 * m]) }
  return {type: 'mesh3d', x: V.map(a => a[0]), y: V.map(a => a[1]), z: V.map(a => a[2]), i: F.map(a => a[0]), j: F.map(a => a[1]), k: F.map(a => a[2]), color, opacity: 1} }
const f3 = x => (Math.abs(x) < 5e-4 ? 0 : x).toFixed(3);
function frame({a, b, w}) {
  const T = lin(0, H, NT), eta = t => a + (b - a) * t / H, R = [R0], d = H / NT, sim = (g, t) => d / 6 * (g(t) + 4 * g(t + d / 2) + g(t + d)); for (let i = 0; i < NT; i++) R.push(R[i] + sim(t => Math.tanh(eta(t)), T[i]));
  const at = (r, p, t) => [r * Math.cos(p), r * Math.sin(p), t], disc = (r, t) => lin(0, 1, 8).map(s => ph.map(p => at(r * s, p, t))), I = lin(0, NT, 20), W = I.map(i => ph.map(p => at(R[i], p, T[i])));
  const tr = [surf(disc(R0, 0), '#7F77DD', .9), surf(disc(R[NT], H), '#7F77DD', .6), surf(W, '#D85A30', .38), line([W[0], W[20]], '#993C1D', 7), line([24, 36, 48].map(j => W.map(r => r[j])), '#993C1D', 2), line([[at(0, 0, 0), W[0][0]], [at(0, 0, H), W[20][0]], W.map(r => r[0])], '#4A429E', 3)];
  const top = w == 0, e = top ? b : a, p = top ? at(R[NT], A0, H) : at(R0, A0, 0), c = Math.cosh(e), s = Math.sinh(e), k = .62, N = [0, 0, k], n = [k, 0, 0], u = [k * s, 0, k * c], r = [k * c, 0, k * s], tip = v => v.map((q, i) => q + p[i]);
  tr.push(arrow(p, N, '#3C3489'), arrow(p, n, '#444444'), arrow(p, r, '#712B13')); if (Math.abs(e) > .02) tr.push(arrow(p, u, '#D85A30'), line([lin(0, e, 16).map(q => tip([k * .72 * Math.sinh(q), 0, k * .72 * Math.cosh(q)]))], '#111111', 6));
  // 2 int sqrt(h_B) Theta by direct integration, against its four parts;  sqrt(h_B) = R/cosh, Theta = 1/(R sqrt(1-R'^2)) + R''/(1-R'^2)^(3/2)
  const de = (b - a) / H; let all = 0, kin = 0; for (let i = 0; i < NT; i++) { const Rm = t => R[i] + (t - T[i]) * Math.tanh(eta((t + T[i]) / 2)), th = t => { const g = Math.cosh(eta(t)), q = Rm(t); return q / g * (g / q + g ** 3 * de / g ** 2) }; all += sim(th, T[i]); kin += sim(t => eta(t) * Math.tanh(eta(t)), T[i]) }
  const L = {N: {p: tip(N), t: tex`\cn{N^\alpha}`, d: [-16, -12]}, n: {p: tip(n), t: tex`n^\alpha`, d: [16, 12]}, r: {p: tip(r), t: tex`r^\alpha`, d: [18, e >= 0 ? -10 : 14]}, Sf: {p: W[20][40], t: tex`\Sigma_f`, d: [-18, -8]}, Si: {p: W[0][40], t: tex`\Sigma_i`, d: [-18, 10]}, B: {p: W[10][62], t: tex`B`, d: [-14, 0]}};
  if (Math.abs(e) > .02) { L.u = {p: tip(u), t: tex`\ct{u^\alpha}`, d: [e > 0 ? 14 : -16, -12]}; L.e = {p: tip([k * .72 * Math.sinh(e / 2), 0, k * .72 * Math.cosh(e / 2)]), t: tex`\eta`, d: [e > 0 ? -12 : 12, -10]} }
  const cf = 2 * TP * R[NT] * b, ci = 2 * TP * R0 * a;
  return {traces: tr, labels: L, num: [[tex`2\int_B\sqrt{h_B}\,\Theta`, f3(2 * TP * all)], [tex`2\int dt\oint\sqrt s\,N k_S`, f3(2 * TP * H)], [tex`2\oint_{S_f}\sqrt s\,\eta`, f3(cf)], [tex`-2\oint_{S_i}\sqrt s\,\eta`, f3(-ci)], [tex`-2\int dt\oint\eta\,\partial_t\sqrt s`, f3(-2 * TP * kin)]]} }
return {cam: [.75, -1.6, .5], box: [[-2.9, 3.6], [-2.9, 2.9], [-.05, 2.75]], frame, controls: [
  {id: 'a', kind: 'range', label: txt`$\eta$ on $\Sigma_i$`, min: -.9, max: 1, step: .05, init: 0, digits: 2},
  {id: 'b', kind: 'range', label: txt`$\eta$ on $\Sigma_f$`, min: -.9, max: 1, step: .05, init: .7, digits: 2},
  {id: 'w', kind: 'choice', label: txt`Arrows at`, values: [txt`$S_f$`, txt`$S_i$`], init: 0}]};
