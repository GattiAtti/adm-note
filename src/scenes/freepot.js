//@hill
// Magnetic flux tube B = b exp(-r^2/w^2) e_z at rest, E = 0.  The free function A_0 = c psi(y) is drawn as a hill below; then A(t) = A(0) + t c grad psi, although nothing physical changes.
const BB = 1.5, WW = .8, PC = [.55, .4], PW = .7, LOW = -1.75, LOOP = 1.05, MK = [.9, -.6], GG = lin(-1.6, 1.6, 8), HG = lin(-1.8, 1.8, 36);
const psi = (x, y) => Math.exp(-((x - PC[0]) ** 2 + (y - PC[1]) ** 2) / PW), dpsi = (x, y) => [-2 * (x - PC[0]) / PW * psi(x, y), -2 * (y - PC[1]) / PW * psi(x, y)], Bz = (x, y) => BB * Math.exp(-(x * x + y * y) / WW ** 2);
const start = (x, y) => { const r = x * x + y * y, k = r < 1e-9 ? BB / 2 : BB * WW ** 2 / 2 * (1 - Math.exp(-r / WW ** 2)) / r; return [-y * k, x * k] }, pot = (c, t, x, y) => { const a = start(x, y), d = dpsi(x, y); return [a[0] + t * c * d[0], a[1] + t * c * d[1]] };
const many = (L, color, r = .02) => { const a = L.filter(([, d]) => Math.hypot(...d) > .035).map(([p, d]) => { const l = Math.hypot(...d); return [...p, ...d, r, Math.min(.12, .45 * l)] }); return a.length ? [ADMGL.solid({type: 'mesh3d', a, color, opacity: 1})] : [] };
function frame({c, t}) {
  const nodes = GG.flatMap(x => GG.map(y => [x, y])), T = [], k = .42, HI = .5, hill = HG.map(x => HG.map(y => [x, y, LOW + HI * c * psi(x, y)])), sq = z => [[[-1.8, -1.8, z], [1.8, -1.8, z], [1.8, 1.8, z], [-1.8, 1.8, z], [-1.8, -1.8, z]]];
  T.push(surf(HG.map(x => HG.map(y => [x, y, 0])), '#E9E7DF', .45), line(sq(0), '#B9B6A8', 3), surf(hill, '#5BAA92', .75), line([...hill.filter((_, i) => i % 6 == 0), ...lin(0, 36, 6).map(j => hill.map(r => r[Math.round(j)]))], '#0F6E56', 2), line(sq(LOW), '#9CC9BB', 2));
  const tube = lin(-1, 1, 4).flatMap(a => lin(-1, 1, 4).map(b => [a * .9, b * .9])).filter(p => Math.hypot(...p) < 1.1); T.push(...many(tube.map(p => [[...p, 0], [0, 0, .75 * Bz(...p)]]), '#A3237F', .022));
  T.push(line(nodes.map(p => { const a = start(...p); return [[...p, .02], [p[0] + k * a[0], p[1] + k * a[1], .02]] }), '#A9C3DE', 4), ...many(nodes.map(p => { const a = pot(c, t, ...p); return [[...p, .03], [k * a[0], k * a[1], 0]] }), '#185FA5'));
  T.push(line([lin(0, TP, 72).map(a => [LOOP * Math.cos(a), LOOP * Math.sin(a), .03])], '#222222', 5), dots([[...MK, .04]], '#111111', 8));
  let loop = 0; for (let i = 0; i < 240; i++) { const a = TP * i / 240, v = pot(c, t, LOOP * Math.cos(a), LOOP * Math.sin(a)); loop += LOOP * TP / 240 * (v[1] * Math.cos(a) - v[0] * Math.sin(a)) }
  const A = pot(c, t, ...MK), h = 1e-3, E = [0, 1].map(i => c * dpsi(...MK)[i] - (pot(c, t + h, ...MK)[i] - pot(c, t - h, ...MK)[i]) / (2 * h));
  const X = (a, b) => pot(c, t, a, b), rot = (X(MK[0] + h, MK[1])[1] - X(MK[0] - h, MK[1])[1] - X(MK[0], MK[1] + h)[0] + X(MK[0], MK[1] - h)[0]) / (2 * h);
  return {traces: T, labels: {B: {p: [0, 0, .75 * BB], t: tex`\cy{B^a}`, d: [16, -8]}, A: {p: [-1.6, 1.6, .03], t: tex`\cx{A_a}`, d: [-10, -18]}, h: {p: [PC[0], PC[1], LOW + HI * c], t: tex`\cs{A_0}`, d: [0, -16]}, C: {p: [LOOP * Math.cos(4), LOOP * Math.sin(4), .03], t: tex`C`, d: [0, 16]}},
    num: [[tex`\cx{A_1}`, f3(A[0])], [tex`\cx{A_2}`, f3(A[1])], [tex`\ct{E_1}`, f3(E[0])], [tex`\ct{E_2}`, f3(E[1])], [tex`\cy{B_3}`, f3(rot)], [tex`\oint_C\cx{A_a}\,dy^a`, f3(loop)]]} }
return {cam: [.9, -1.5, .8], box: [[-1.9, 1.9], [-1.9, 1.9], [-2.3, 1.2]], sample: [{c: 1, t: 1}], frame, controls: [
  {id: 'c', kind: 'range', label: txt`Height of $\cs{A_0}$`, min: -1, max: 1, step: .05, init: .8, digits: 2},
  {id: 't', kind: 'range', label: txt`Time $t$`, min: 0, max: 1, step: .01, init: .5, digits: 2, play: 4}]};
