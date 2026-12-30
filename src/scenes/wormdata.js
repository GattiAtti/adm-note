// Initial sheet of the wormhole: h = d rho^2 + q^2 d phi^2 with q = r_+ cosh(a rho), K_ab = 0, l = 1.  Rbar = -2 q''/q = -2 a^2; the constraint asks for Rbar = 2 Lambda = -2.
// Drawn as a surface of revolution with the same inner geometry: radius q, height z with dz^2 = d rho^2 - dq^2, as far as |q'| < 1.
const TP = 2 * Math.PI, lin = (a, b, n) => Array.from({length: n + 1}, (_, i) => a + (b - a) * i / n), ph = lin(0, TP, 64), X = 1.6;
const line = (cs, color, width) => { const x = [], y = [], z = []; for (const c of cs) { for (const p of c) { x.push(p[0]); y.push(p[1]); z.push(p[2]) } x.push(null); y.push(null); z.push(null) } return {type: 'scatter3d', mode: 'lines', x, y, z, line: {color, width}} };
function frame({r, a}) {
  const q = s => r * Math.cosh(a * s), dq = s => r * a * Math.sinh(a * s), end = a * r > 0 ? Math.min(X, Math.asinh(.999 / (a * r)) / a) : X, n = 40, S = lin(-end, end, 2 * n), z = [0]; let h = 0;
  for (let i = 1; i <= n; i++) { const s0 = end * (i - 1) / n, s1 = end * i / n, g = s => Math.sqrt(Math.max(0, 1 - dq(s) ** 2)); h += (s1 - s0) / 6 * (g(s0) + 4 * g((s0 + s1) / 2) + g(s1)); z.push(h) }
  const H = i => Math.sign(i - n) * z[Math.abs(i - n)], ring = (i, o = 0) => ph.map(p => [(q(S[i]) + o) * Math.cos(p), (q(S[i]) + o) * Math.sin(p), H(i)]), G = S.map((_, i) => ring(i)), ok = Math.abs(a - 1) < .001, res = 2 - 2 * a * a, c = ok ? '#7F77DD' : '#E3A08A', A = -.95;
  const mer = S.map((s, i) => [(q(s) + .012) * Math.cos(A), (q(s) + .012) * Math.sin(A), H(i)]), k = n + Math.round(n * .7);
  const T = [{type: 'surface', x: G.map(r => r.map(p => p[0])), y: G.map(r => r.map(p => p[1])), z: G.map(r => r.map(p => p[2])), flat: 1, cmin: 0, cmax: 1, colorscale: [[0, c], [1, c]], opacity: .85},
    line(lin(0, 2 * n, 10).map(i => ring(i, .004)), ok ? '#4A429E' : '#A0563D', 2), line([ring(n, .012)], '#222222', 9), line([mer], '#185FA5', 8), line([ring(k, .012)], '#0F6E56', 7)];
  return {traces: T, labels: {t: {p: ring(n, .02)[50], t: tex`2\pi r_+`, d: [-40, 6]}, m: {p: mer[n + Math.round(n * .35)], t: tex`\cx{\rho}`, d: [18, 0]}, q: {p: ring(k, .02)[4], t: tex`2\pi q(\rho)`, d: [44, 0]}, S: {p: ring(2 * n)[20], t: tex`\Sigma_0`, d: [0, -18]}},
    num: [[tex`\bar R\,\ell^2`, (-2 * a * a || 0).toFixed(2)], [tex`2\Lambda\ell^2`, '-2.00'], [tex`(\bar R-2\Lambda)\,\ell^2`, (ok ? 0 : res).toFixed(2)], [tex`K_{ab}`, '0']]} }
return {cam: [1.2, -1.5, .6], box: [[-1.3, 1.3], [-1.3, 1.3], [-1.65, 1.65]], sample: [{r: .3, a: 1}, {r: .8, a: 0}], small: true, frame, controls: [
  {id: 'a', kind: 'range', label: txt`Shape $a$`, min: 0, max: 1.6, step: .05, init: 1, digits: 2},
  {id: 'r', kind: 'range', label: txt`Throat $r_+/\ell$`, min: .2, max: .8, step: .05, init: .3, digits: 2}]};
