//@hill
// Flat space-time, old sheets T = const, new time t' = T - A f(X, Y).  At the event with X = x, Y = -0.35 x: the two normals differ by a boost with v = A |df|.
const RS = lin(-1.7, 1.7, 48), T1 = [0, .55], fn = (A, x, y) => A / A0 * f(x, y), sl = (A, x, y) => A / A0 * Math.hypot(...df(x, y));
function frame({A, x}) {
  const T = [], L = {}, y = -.35 * x, g = df(x, y).map(c => A / A0 * c), v = Math.hypot(...g), ok = v < .999, p = [x, y, fn(A, x, y)], q = Math.sqrt(Math.max(0, 1 - v * v)), l = .75, F = [tex`t'=0`, tex`t'=0.55`];
  T1.forEach((t, i) => { const G = RS.map(a => RS.map(b => [a, b, t + fn(A, a, b)])); T.push({type: 'surface', x: G.map(r => r.map(c => c[0])), y: G.map(r => r.map(c => c[1])), z: G.map(r => r.map(c => c[2])), surfacecolor: RS.map(a => RS.map(b => sl(A, a, b))), cmin: 0, cmax: 2, colorscale: [[0, '#7F77DD'], [.499, '#BDB8F0'], [.501, '#8C8A84'], [1, '#6F6D68']], opacity: i ? .3 : .85},
      line([0, 48].flatMap(k => [G[k], G.map(r => r[k])]), '#4A429E', 3)); if (!i) T.push(line([6, 12, 18, 24, 30, 36, 42].flatMap(k => [G[k], G.map(r => r[k])]).map(c => c.map(q => add(q, [0, 0, .008]))), '#6A63B8', 1.5)); L['s' + i] = {p: G[48][4], t: F[i], d: [30, 6]} });
  const s = .5, tile = [-s, s].map(a => [-s, s].map(b => [x + a, y + b, p[2]])); T.push(surf(tile, '#9A9A9A', .5), line([[tile[0][0], tile[0][1], tile[1][1], tile[1][0], tile[0][0]]], '#555555', 2), surf(cone(p, .7), '#EF9F27', .22), ...arrow(p, [0, 0, l], '#222222', .024), dots([p], '#111111', 7)); L.o = {p: add(p, [0, 0, l]), t: tex`N^\alpha`, d: [-20, -4]};
  if (ok && v > .04) { const c = l / Math.hypot(1, v), m = [g[0] * c, g[1] * c, c]; T.push(...arrow(p, m, '#3C3489', .028)); L.n = {p: add(p, m), t: tex`\cn{N'^\alpha}`, d: [g[0] > 0 ? 22 : -24, 10]}; if (g[0] <= 0) L.o.d = [20, -4] }
  return {traces: T, labels: L, num: [[tex`v`, f3(v)], [tex`g^{t't'}=-1+v^2`, f3(v * v - 1)], [tex`\cn{N'}=1/\sqrt{1-v^2}`, ok ? f3(1 / q) : 'none'], [tex`|\cs{\text{shift}'}|=v/\sqrt{1-v^2}`, ok ? f3(v / q) : 'none']]} }
return {cam: [.9, -1.6, .55], box: [[-1.75, 1.75], [-1.75, 1.75], [-.1, 2.6]], sample: [{A: 1.6, x: .8}], frame, controls: [
  {id: 'A', kind: 'range', label: txt`Height $A$ of the change`, min: 0, max: 1.6, step: .02, init: .9, digits: 2},
  {id: 'x', kind: 'range', label: txt`Move the event`, min: -1.4, max: 1.4, step: .02, init: .76, digits: 2, play: 4}]};
