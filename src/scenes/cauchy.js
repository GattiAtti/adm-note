//@hill
// Flat space-time with one direction left out.  The sheet T = A exp(-(X^2+Y^2)/W0), flat for A = 0; five causal curves with speeds up to v; the past of an event P and the part of the sheet it depends on.
const TA = -1.35, TB = 1.75, RS = lin(-1.7, 1.7, 40), PX = [.15, -.25], hgt = (A, x, y) => A / A0 * f(x, y);
const PATH = [v => () => [-1.1, .75], v => s => [.95 - .3 * v + .5 * v * s * .96, 1.0 - v * s * .28], v => s => [-.95 + v / 3.2 * Math.sin(3.2 * s), -1.05], v => s => [.95 + v / 3 * Math.cos(3 * s), -.85 + v / 3 * Math.sin(3 * s)], (v, P) => s => [PX[0] + (s - P) * Math.cos(2.4), PX[1] + (s - P) * Math.sin(2.4)]], COL = ['#444444', '#444444', '#444444', '#444444', '#C98A12'];
function frame({A, P, v}) {
  const T = [], S = RS.map(x => RS.map(y => [x, y, hgt(A, x, y)])), G = lin(-1.7, 1.7, 8).flatMap(a => [RS.map(b => [a, b, hgt(A, a, b) + .006]), RS.map(b => [b, a, hgt(A, b, a) + .006])]);
  T.push(surf(S, '#7F77DD', .5), line(G, '#6A62C4', 2), line([RS.map(y => [-1.7, y, hgt(A, -1.7, y)]), RS.map(y => [1.7, y, hgt(A, 1.7, y)]), RS.map(x => [x, -1.7, hgt(A, x, -1.7)]), RS.map(x => [x, 1.7, hgt(A, x, 1.7)])], '#4A429E', 4));
  // the past of P down to the sheet: along each ray P - s (cos, sin, 1) the sheet is met once, found by halving
  const base = lin(0, TP, 72).map(a => { let l = 0, h = 3.5; const at = s => [PX[0] - s * Math.cos(a), PX[1] - s * Math.sin(a), P - s]; for (let i = 0; i < 40; i++) { const m = (l + h) / 2, q = at(m); q[2] > hgt(A, q[0], q[1]) ? l = m : h = m } return at(l) }), top = [...PX, P];
  T.push(surf([base.map(() => top), base], '#EF9F27', .3), surf(lin(0, 1, 8).map(k => base.map(q => { const x = PX[0] + k * (q[0] - PX[0]), y = PX[1] + k * (q[1] - PX[1]); return [x, y, hgt(A, x, y) + .012] })), '#EF9F27', .6), line([base], '#8A6212', 6), dots([top], '#8A6212', 12));
  const hits = []; const count = PATH.map((mk, i) => { const X = mk(v, P), g = s => { const [x, y] = X(s); return s - hgt(A, x, y) }, n = 400, ts = lin(TA, TB, n); let c = 0; for (let j = 0; j < n; j++) if (g(ts[j]) <= 0 && g(ts[j + 1]) > 0) { c++; let l = ts[j], h = ts[j + 1]; for (let q = 0; q < 40; q++) { const m = (l + h) / 2; g(m) > 0 ? h = m : l = m } hits.push([...X(l), l]) } else if (g(ts[j]) > 0 && g(ts[j + 1]) <= 0) c++; T.push(line([lin(TA, TB, 90).map(s => [...X(s), s])], COL[i], i == 4 ? 7 : 6)); return c });
  T.push(dots(hits, '#B8441E', 11)); const g = df(...MK).map(c => c * A / A0);
  return {traces: T, labels: {S: {p: [1.7, -1.7, hgt(A, 1.7, -1.7)], t: tex`\Sigma`, d: [14, 10]}, P: {p: top, t: tex`P`, d: [14, -8]}, D: {p: [PX[0], PX[1], hgt(A, ...PX)], t: tex`D`, d: [0, 0]}},
    num: [[tex`h_{11}`, f3(1 - g[0] ** 2)], [tex`h_{12}`, f3(-g[0] * g[1])], [tex`h_{22}`, f3(1 - g[1] ** 2)], [tex`\bar R\ \text{at the middle}`, f3(-8 * A * A / W0 ** 2)], [tex`\text{crossings of the five curves}`, count.join(', ')]]} }
const MK = [.55, -.5];
return {cam: [.8, -1.6, .55], box: [[-2.1, 2.1], [-2.1, 2.1], [-1.45, 1.85]], frame, controls: [
  {id: 'P', kind: 'range', label: txt`Time of the event $P$`, min: .6, max: 1.4, step: .01, init: 1.1, digits: 2},
  {id: 'v', kind: 'range', label: txt`Speed of the dark curves`, min: 0, max: 1, step: .02, init: .7, digits: 2},
  {id: 'A', kind: 'range', label: txt`Bend the sheet`, min: 0, max: .45, step: .01, init: 0, digits: 2}]};
