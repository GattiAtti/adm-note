//@hill
// Two charges at rest on the x axis, q1 = 1 at x = -D and q2 at x = D, Heaviside-Lorentz units: E = sum q r/(4 pi r^3).  A sphere around (c, 0, 0) with radius R; the flux through it from the exact flux of each charge through a cap.
const D = .92, LIM = 2.6, FOUR = 4 * Math.PI, NL = 10, NPHI = 6, store = {};
const field = (Q, x, r) => { let a = 0, b = 0; for (const [q, x0] of Q) { const d = x - x0, l = Math.hypot(d, r) ** 3 * FOUR; a += q * d / l; b += q * r / l } return [a, b] };
// field lines in the half-plane (x, r >= 0): equal shares of the flux of a positive charge, fourth-order Runge-Kutta steps of fixed length
function lines(q2) { const Q = [[1, -D], [q2, D]], key = q2.toFixed(1); if (store[key]) return store[key]; const out = [], u = (x, r) => { const [a, b] = field(Q, x, r), l = Math.hypot(a, b) || 1; return [a / l, b / l] };
  for (const [q, x0] of Q) { const n = Math.round(NL * q); for (let i = 0; i < n; i++) { const b = Math.acos(1 - (2 * i + 1) / n), h = .03; let x = x0 + .07 * Math.cos(b), r = .07 * Math.sin(b); const c = [[x0, 0], [x, r]];
    for (let k = 0; k < 400; k++) { const [a1, b1] = u(x, r), [a2, b2] = u(x + h / 2 * a1, r + h / 2 * b1), [a3, b3] = u(x + h / 2 * a2, r + h / 2 * b2), [a4, b4] = u(x + h * a3, r + h * b3); x += h / 6 * (a1 + 2 * a2 + 2 * a3 + a4); r += h / 6 * (b1 + 2 * b2 + 2 * b3 + b4); if (Math.hypot(x, r) > LIM) break; if (q2 < 0 && Math.hypot(x - D, r) < .06) { c.push([D, 0]); break } c.push([x, r]) } out.push(c) } } return store[key] = out }
function frame({q2, c, R}) {
  const Q = [[1, -D], [q2, D]], T = [], LN = lines(q2), spin = (x, r, a) => [x, r * Math.cos(a), r * Math.sin(a)], az = lin(0, NPHI, NPHI).slice(0, NPHI).map(i => TP * (i + .25) / NPHI);
  T.push(line(az.flatMap(a => LN.map(l => l.map(([x, r]) => spin(x, r, a)))), '#D9906F', 2.5));
  const heads = []; for (const a of az) for (const l of LN) { const i = Math.min(16, l.length >> 1); if (i > 1) { const p = spin(...l[i - 1], a), q = spin(...l[i], a), d = q.map((v, k) => v - p[k]), n = Math.hypot(...d); heads.push([...p, ...d.map(v => .13 * v / n), .012, .12]) } } if (heads.length) T.push(ADMGL.solid({type: 'mesh3d', a: heads, color: '#D85A30', opacity: 1}));
  const th = lin(0, Math.PI, 40), ph = lin(0, TP, 48), P = th.map(b => ph.map(a => spin(c + R * Math.cos(b), R * Math.sin(b), a))), S = 4 * Math.PI * R * R, En = b => { const [x, r] = field(Q, c + R * Math.cos(b), R * Math.sin(b)); return x * Math.cos(b) + r * Math.sin(b) };
  T.push({type: 'surface', x: P.map(r => r.map(p => p[0])), y: P.map(r => r.map(p => p[1])), z: P.map(r => r.map(p => p[2])), surfacecolor: th.map(b => { const v = Math.max(-2, Math.min(2, S * En(b))); return ph.map(() => v) }), cmin: -2, cmax: 2, colorscale: [[0, '#185FA5'], [.25, '#85B7EB'], [.5, '#F3F1EC'], [.75, '#F0997B'], [1, '#993C1D']], opacity: .55, bar: [[-2, '≤ −2'], [-1, '−1'], [0, '0'], [1, '1'], [2, '≥ 2']]});
  const arr = []; for (const b of [.35, .9, 1.4, 1.95, 2.5, Math.PI - .12]) for (let k = 0; k < 6; k++) { const a = TP * (k + .5) / 6, [x, r] = field(Q, c + R * Math.cos(b), R * Math.sin(b)), l = Math.hypot(x, r), m = Math.min(.55, .3 * S * l); if (m < .04) continue; const d = spin(x, r, a).map(v => v * m / l); arr.push([...spin(c + R * Math.cos(b), R * Math.sin(b), a), ...d, .018, Math.min(.13, .45 * m)]) } if (arr.length) T.push(ADMGL.solid({type: 'mesh3d', a: arr, color: '#8A3A18', opacity: 1}));
  T.push(dots([[-D, 0, 0]], '#B8441E', 13)); if (Math.abs(q2) > .01) T.push(dots([[D, 0, 0]], q2 > 0 ? '#B8441E' : '#185FA5', 5 + 8 * Math.sqrt(Math.abs(q2))));
  // the flux through the cap from the right pole to the angle b is sum q/2 (cos beta(0) - cos beta(b)); its increments are collected by sign
  const cap = b => { const x = c + R * Math.cos(b), r = R * Math.sin(b); return Q.reduce((s, [q, x0]) => s - q / 2 * (x - x0) / Math.hypot(x - x0, r), 0) }; let out = 0, inn = 0, last = cap(0); for (let i = 1; i <= 3000; i++) { const v = cap(Math.PI * i / 3000), d = v - last; d > 0 ? out += d : inn -= d; last = v }
  const enc = Q.reduce((s, [q, x0]) => s + (Math.abs(x0 - c) < R ? q : 0), 0);
  return {traces: T, labels: {a: {p: [-D, 0, 0], t: tex`q_1`, d: [0, 20]}, b: {p: [D, 0, 0], t: tex`q_2`, d: [0, 20]}, s: {p: [c, 0, R], t: tex`S`, d: [0, -12]}},
    num: [[tex`\text{flows out}`, f3(out)], [tex`\text{flows in}`, f3(inn)], [tex`\oint_S\ct{E^a}\,dS_a`, f3(out - inn)], [tex`\text{charge inside}`, f3(enc)]]} }
return {cam: [.5, -1.7, .6], box: [[-2.65, 2.65], [-2.65, 2.65], [-2.65, 2.65]], frame, controls: [
  {id: 'q2', kind: 'range', label: txt`Second charge $q_2$`, min: -1, max: 1, step: .1, init: -1, digits: 1},
  {id: 'c', kind: 'range', label: txt`Position of the sphere`, min: -1.5, max: 1.5, step: .05, init: -.9, digits: 2},
  {id: 'R', kind: 'range', label: txt`Radius of the sphere`, min: .3, max: 2.4, step: .05, init: .7, digits: 2}]};
