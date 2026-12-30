//@hill
// Flat space-time, lapse 1 and shift 0 for ever.  The first sheet T = A f(X, Y) and the labels on it are still free: x(t, y) = x0(y) + t n(x0(y)) with the unit normal n of the first sheet.
const TS = [0, .5, 1], PM = [.55, -.5], G1 = lin(-1.5, 1.5, 30), CV = [-1.2, -.6, 0, .6, 1.2], LB = [tex`\Sigma_0`, tex`\Sigma_{0.5}`, tex`\Sigma_1`];
const first = (A, x, y) => { const k = A / A0, g = df(x, y).map(c => k * c), q = Math.sqrt(1 - g[0] ** 2 - g[1] ** 2); return {p: [x, y, k * f(x, y)], n: [g[0] / q, g[1] / q, 1 / q], g, q} };
const at = (A, x, y, t, o = 0) => { const {p, n} = first(A, x, y); return [p[0] + t * n[0], p[1] + t * n[1], p[2] + t * n[2] + o] };
// h_ab and K_ab of the first sheet, then K = sum k/(1 + t k) on the sheet t
function trace(A, x, y, t) { const {g, q} = first(A, x, y), e = A / A0 * f(x, y), H = [4 * x * x / W0 ** 2 * e - 2 / W0 * e, 4 * x * y / W0 ** 2 * e, 4 * y * y / W0 ** 2 * e - 2 / W0 * e].map(v => v / q), h = [1 - g[0] ** 2, -g[0] * g[1], 1 - g[1] ** 2], d = h[0] * h[2] - h[1] ** 2, tr = (h[2] * H[0] - 2 * h[1] * H[1] + h[0] * H[2]) / d, de = (H[0] * H[2] - H[1] ** 2) / d; return (tr + 2 * t * de) / (1 + t * tr + t * t * de) }
function frame({A, c, t}) {
  const C = c * Math.PI / 180, lab = (u, v) => [u * Math.cos(C) - v * Math.sin(C), u * Math.sin(C) + v * Math.cos(C)], T = [], L = {}, sh = s => G1.map(x => G1.map(y => at(A, x, y, s))), edge = s => [G1.map(y => at(A, -1.5, y, s)), G1.map(y => at(A, 1.5, y, s)), G1.map(x => at(A, x, -1.5, s)), G1.map(x => at(A, x, 1.5, s))];
  const inside = p => Math.max(Math.abs(p[0]), Math.abs(p[1])) <= 1.5, grid = s => CV.flatMap(a => [lin(-2.1, 2.1, 56).map(b => lab(a, b)), lin(-2.1, 2.1, 56).map(b => lab(b, a))]).map(l => l.map(p => inside(p) ? at(A, ...p, s, .008) : [null, null, null]));
  TS.forEach((s, i) => { T.push(surf(sh(s), '#7F77DD', i ? .3 : .6), line(edge(s), '#7F77DD', 2)); L['s' + i] = {p: at(A, 1.5, -1.5, s), t: LB[i], d: [22, 8]} }); T.push(surf(sh(t), '#D9A441', .55), line(edge(t), '#8A6212', 4), line(grid(0), '#8D87D8', 2), line(grid(t), '#444444', 3));
  const pts = CV.flatMap(a => CV.map(b => lab(a, b))).filter(inside), M = lab(...PM), m = first(A, ...M), P = at(A, ...M, t), E = [[1, 0], [0, 1]].map(u => { const s = 1e-4, d = lab(...u), a = at(A, M[0] + s * d[0], M[1] + s * d[1], t), b = at(A, M[0] - s * d[0], M[1] - s * d[1], t); return a.map((v, k) => (v - b[k]) / (2 * s)) });
  T.push(line(pts.map(p => [at(A, ...p, 0), at(A, ...p, 1)]), '#E9A58E', 3), line([[at(A, ...M, 0), at(A, ...M, 1)]], '#C2410C', 8), dots(pts.map(p => at(A, ...p, t)), '#8A3A18', 3), dots([P], '#111111', 7), ...arrow(P, m.n.map(v => .55 * v), '#3C3489', .026)); L.n = {p: add(P, m.n.map(v => .55 * v)), t: tex`\ct{(\partial_t)^\alpha}=\cn{N^\alpha}`, d: [46, -8]};
  return {traces: T, labels: L, num: [[tex`\cn{N}`, f3(Math.sqrt(-ip(m.n, m.n)))], [tex`\cs{N_1}`, f3(ip(m.n, E[0]))], [tex`\cs{N_2}`, f3(ip(m.n, E[1]))], [tex`K\ \text{at the marked point}`, f3(trace(A, ...M, t))]]} }
return {cam: [1.0, -1.6, .5], box: [[-1.8, 1.8], [-1.8, 1.8], [-.5, 1.9]], frame, controls: [
  {id: 'A', kind: 'range', label: txt`Bend the first sheet`, min: -.45, max: .45, step: .01, init: .4, digits: 2},
  {id: 'c', kind: 'range', label: txt`Turn its labels in degrees`, min: 0, max: 90, step: 5, init: 0, digits: 0},
  {id: 't', kind: 'range', label: txt`Time $t$`, min: 0, max: 1, step: .01, init: .7, digits: 2, play: 3}]};
