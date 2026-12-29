// The Hamiltonian constraint in 2+1 dimensions, h_ab = delta_ab at the point considered:
// Rbar = K_ab K^ab - K^2 = v^2 + w^2 - u^2,  u = (K11+K22)/sqrt2, v = (K11-K22)/sqrt2, w = sqrt2 K12.
const lin = (a, b, n) => Array.from({length: n + 1}, (_, i) => a + (b - a) * i / n), TP = 2 * Math.PI, M = 2, ph = lin(0, TP, 48);
const sheet = (g, col, op) => ({type: 'surface', x: g.map(r => r.map(p => p[0])), y: g.map(r => r.map(p => p[1])), z: g.map(r => r.map(p => p[2])), flat: 1, cmin: 0, cmax: 1, colorscale: [[0, col], [1, col]], opacity: op});
const line = (cs, color, width) => { const x = [], y = [], z = []; for (const c of cs) { for (const p of c) { x.push(p[0]); y.push(p[1]); z.push(p[2]) } x.push(null); y.push(null); z.push(null) } return {type: 'scatter3d', mode: 'lines', x, y, z, line: {color, width}} };
const dot = (p, color, size) => ({type: 'scatter3d', mode: 'markers', x: [p[0]], y: [p[1]], z: [p[2]], marker: {color, size}});
const tube = (f, us) => us.map(u => ph.map(a => [f(u) * Math.cos(a), f(u) * Math.sin(a), u]));
const fx = x => (Math.abs(x) < 5e-4 ? 0 : x).toFixed(3);
function frame({R, k, s}) {
  const T = [], A = Math.sqrt(M * M + Math.max(R, 0));
  T.push(sheet(tube(u => Math.abs(u), lin(-M, M, 40)), '#EF9F27', .16));
  const grid = g => T.push(line([...g.filter((_, i) => i % 5 == 0), ...lin(0, 40, 10).map(j => g.map(r => r[Math.round(j)]))], '#4A429E', 2));
  if (R >= 0) { const g = tube(u => Math.sqrt(u * u + R), lin(-M, M, 40)); T.push(sheet(g, '#7F77DD', .6)); grid(g) }
  else for (const q of [1, -1]) { const m = Math.sqrt(-R), g = lin(0, 1, 20).map(t => { const u = m + (M - m) * t * t; return ph.map(a => [Math.sqrt(u * u + R) * Math.cos(a), Math.sqrt(u * u + R) * Math.sin(a), q * u]) }); T.push(sheet(g, '#7F77DD', .6)); grid(g) }
  // the point on the surface: height u = K/sqrt2 and direction s; for R < 0 it needs |u| >= sqrt(-R)
  let u = k / Math.SQRT2; if (R < 0 && Math.abs(u) < Math.sqrt(-R)) u = (u < 0 ? -1 : 1) * Math.sqrt(-R);
  const r = Math.sqrt(Math.max(0, u * u + R)), p = [r * Math.cos(s), r * Math.sin(s), u], K11 = (u + p[0]) / Math.SQRT2, K22 = (u - p[0]) / Math.SQRT2, K12 = p[1] / Math.SQRT2, X = 2.35;
  T.push(line([[[0, 0, -2.3], [0, 0, 2.3]], [[-X, 0, 0], [X, 0, 0]], [[0, -X, 0], [0, X, 0]]], '#8A8A8A', 3), line([[[0, 0, u], p]], '#0F6E56', 6), dot(p, '#B8441E', 8), dot([0, 0, 0], '#222222', 4));
  return {traces: T, labels: {u: {p: [0, 0, 2.3], t: tex`K`, d: [16, -8]}, v: {p: [X, 0, 0], t: tex`K_{11}-K_{22}`, d: [10, 16]}, w: {p: [0, X, 0], t: tex`2K_{12}`, d: [16, -10]}, p: {p, t: tex`\ct{K_{ab}}`, d: [26, -12]}},
    num: [[tex`K_{11}`, fx(K11)], [tex`K_{22}`, fx(K22)], [tex`K_{12}`, fx(K12)], [tex`K`, fx(K11 + K22)], [tex`K_{ab}K^{ab}-K^2`, fx(K11 ** 2 + K22 ** 2 + 2 * K12 ** 2 - (K11 + K22) ** 2)], [tex`\bar R`, fx(R)]]} }
return {cam: [1.3, -1.4, .55], box: [[-2.9, 2.9], [-2.9, 2.9], [-2.4, 2.4]], sample: [{R: 2}], frame, controls: [
  {id: 'R', kind: 'range', label: txt`Curvature $\bar R$ of the slice`, min: -2, max: 2, step: .1, init: 1, digits: 1},
  {id: 'k', kind: 'range', label: txt`Trace $K$`, min: -2.6, max: 2.6, step: .1, init: 1.2, digits: 1},
  {id: 's', kind: 'range', label: txt`Direction`, min: 0, max: 6.28, step: .02, init: 5.4, digits: 2}]};
