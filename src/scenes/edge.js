// Euclidean space: two half planes joined by a cylindrical strip of radius rho; the normal turns by theta.  K = 1/rho on the strip and 0 elsewhere, so the integral of K per length is theta.
const lin = (a, b, n) => Array.from({length: n + 1}, (_, i) => a + (b - a) * i / n), D = 1.3, LEN = 1.7;
const line = (cs, color, width) => { const x = [], y = [], z = []; for (const c of cs) { for (const p of c) { x.push(p[0]); y.push(p[1]); z.push(p[2]) } x.push(null); y.push(null); z.push(null) } return {type: 'scatter3d', mode: 'lines', x, y, z, line: {color, width}} };
function frame({r, th}) {
  const t = th * Math.PI / 180, k = Math.tan(t / 2), S = [], c = [-r * k, -r];                      // the sharp edge would sit at the origin: horizontal plane z = 0 for x < 0, then turning down by theta
  for (const s of lin(-D, -r * k, 10)) S.push([s, 0, 0]); for (const q of lin(0, t, 24)) S.push([c[0] + r * Math.sin(q), c[1] + r * Math.cos(q), q]); for (const s of lin(r * k, D, 10)) S.push([s * Math.cos(t), -s * Math.sin(t), t]);
  const Y = lin(-LEN / 2, LEN / 2, 6), g = (a, b, col) => { const G = S.slice(a, b).map(q => Y.map(y => [q[0], y, q[1]])); return {type: 'surface', x: G.map(r => r.map(p => p[0])), y: G.map(r => r.map(p => p[1])), z: G.map(r => r.map(p => p[2])), flat: 1, cmin: 0, cmax: 1, colorscale: [[0, col], [1, col]], opacity: .95} };
  const T = [g(0, 11, '#7F77DD'), g(10, 37, '#D85A30'), g(35, 47, '#7F77DD'), line([10, 36].map(i => Y.map(y => [S[i][0], y, S[i][1]])), '#712B13', 4)], y = -LEN / 2, nr = [];
  for (const i of [3, 11, 17, 23, 29, 35, 43]) { const q = S[i], a = [q[0], y, q[1]], e = [q[0] + .42 * Math.sin(q[2]), y, q[1] + .42 * Math.cos(q[2])], w = .06; nr.push([a, e], [[e[0] - w * Math.sin(q[2] + .5), y, e[2] - w * Math.cos(q[2] + .5)], e, [e[0] - w * Math.sin(q[2] - .5), y, e[2] - w * Math.cos(q[2] - .5)]]) } T.push(line(nr, '#3C3489', 6));
  const m = S[23];
  return {traces: T, labels: {a: {p: [S[3][0] + .42 * Math.sin(S[3][2]), y, S[3][1] + .42], t: tex`\cn{n}`, d: [0, -12]}, s: {p: [m[0], LEN / 2, m[1]], t: tex`K=1/\rho`, d: [30, -14]}, p: {p: [S[2][0], LEN / 2, S[2][1]], t: tex`K=0`, d: [0, -14]}},
    num: [[tex`K\ \text{on the strip}`, (1 / r).toFixed(2)], [tex`\text{width of the strip}`, (r * t).toFixed(3)], [tex`\int K\ \text{across the strip}`, t.toFixed(3)], [tex`\theta\ \text{in radians}`, t.toFixed(3)]]} }
return {cam: [1.0, -1.7, .75], box: [[-1.35, 1.35], [-.95, .95], [-1.35, .5]], frame, controls: [
  {id: 'r', kind: 'range', label: txt`Rounding radius $\rho$`, min: .02, max: .7, step: .02, init: .4, digits: 2},
  {id: 'th', kind: 'range', label: txt`Turning angle $\theta$ in degrees`, min: 20, max: 90, step: 5, init: 90, digits: 0}]};
