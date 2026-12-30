//@hill
// Smearing the Gauss law.  Nothing depends on y^3.  Left: the field E with D = d_b E^b as a surface over the plane, and the weight Psi = exp(-|y - c|^2/w^2) below.  Right: the product Psi D, whose volume is G[Psi], and below it the mean value for every centre c.
const SP = .5, QS = [[-.75, 0, 1], [.75, 0, -1]], KE = 1.1, KD = .62, LO = -1.7, HW = .8, R = 1.8, G1 = lin(-R, R, 54), AR = lin(-1.6, 1.6, 8);
const spot = (x, y, w) => QS.reduce((a, [p, q, c]) => { const s = SP * SP + w * w; return a + c / (Math.PI * s) * Math.exp(-((x - p) ** 2 + (y - q) ** 2) / s) }, 0);
const field = (k, x, y) => { if (k) { const e = 1.1 * Math.exp(-(x * x + y * y) / .9); return [-y * e, x * e] } return QS.reduce((a, [p, q, c]) => { const X = x - p, Y = y - q, r = X * X + Y * Y, m = r < 1e-9 ? c / (TP * SP * SP) : c / TP * (1 - Math.exp(-r / SP ** 2)) / r; return [a[0] + m * X, a[1] + m * Y] }, [0, 0]) };
const sq = z => [[[-R, -R, z], [R, -R, z], [R, R, z], [-R, R, z], [-R, -R, z]]], CS = [[0, '#2F6F8F'], [.35, '#9CC3D3'], [.5, '#EFECE3'], [.65, '#E8A58C'], [1, '#B8441E']];
const sheetOf = (g, z0, k, op) => ({type: 'surface', x: G1.map(x => G1.map(() => x)), y: G1.map(() => G1), z: G1.map(x => G1.map(y => z0 + k * g(x, y))), surfacecolor: G1.map(x => G1.map(y => g(x, y))), cmin: -1.3, cmax: 1.3, colorscale: CS, opacity: op});
const net = (g, z0, k, c) => line([...lin(-R, R, 9).map(a => G1.map(b => [a, b, z0 + k * g(a, b)])), ...lin(-R, R, 9).map(a => G1.map(b => [b, a, z0 + k * g(b, a)]))], c, 1.5);
function frame({k, c, w}) {
  const D = k ? () => 0 : (x, y) => spot(x, y, 0), W = (x, y) => Math.exp(-((x - c) ** 2 + y * y) / w ** 2), A = [], B = [], P = (x, y) => W(x, y) * D(x, y), mean = (x, y) => k ? 0 : spot(x, y, w);
  A.push(sheetOf(D, 0, KD, .72), net(D, 0, KD, '#8A8778'), line(sq(0), '#8A8778', 3)); const ar = AR.flatMap(x => AR.map(y => [x, y])).map(p => [p, field(k, ...p)]).filter(([, e]) => KE * Math.hypot(...e) > .11).map(([p, e]) => { const l = KE * Math.hypot(...e); return [p[0], p[1], KD * D(...p) + .03, KE * e[0], KE * e[1], 0, .02, Math.min(.12, .45 * l)] }); A.push(ADMGL.solid({type: 'mesh3d', a: ar, color: '#D85A30', opacity: 1}));
  A.push(surf(G1.map(x => G1.map(y => [x, y, LO + HW * W(x, y)])), '#5BAA92', .75), net(W, LO, HW, '#0F6E56'), line(sq(LO), '#9CC9BB', 2), line([[[c, 0, LO + HW], [c, 0, KD * D(c, 0)]]], '#222222', 3, 'dash'), dots([[c, 0, KD * D(c, 0)]], '#111111', 10));
  B.push(sheetOf(P, 0, KD, .8), net(P, 0, KD, '#8A8778'), line(sq(0), '#8A8778', 3), sheetOf(mean, LO + HW / 2, KD, .8), net(mean, LO + HW / 2, KD, '#8A8778'), line(sq(LO + HW / 2), '#8A8778', 3), line([[[c, 0, KD * P(c, 0)], [c, 0, LO + HW / 2 + KD * mean(c, 0)]]], '#222222', 3, 'dash'), dots([[c, 0, LO + HW / 2 + KD * mean(c, 0)]], '#111111', 10));
  const m = mean(c, 0), hi = k ? 0 : KD * D(-.75, 0);
  return {panels: [{traces: A, labels: {D: {p: [-.75, 0, hi], t: tex`\partial_b\ct{E^b}`, d: [-14, -16]}, W: {p: [c, 0, LO + HW], t: tex`\cs{\Psi}`, d: [20, 6]}}, num: []}, {traces: B, labels: {P: {p: [-R, R, 0], t: tex`\cs{\Psi}\,\partial_b\ct{E^b}`, d: [0, -18]}, m: {p: [-R, R, LO + HW / 2], t: tex`\text{mean value}`, d: [0, -16]}}, num: []}],
    num: [[tex`G[\cs{\Psi}]`, f3(m * Math.PI * w * w)], [tex`\text{mean value }G[\cs{\Psi}]\Big/\!\int\cs{\Psi}`, f3(m)], [tex`\partial_b\ct{E^b}\ \text{at the point}`, f3(D(c, 0))]]} }
return {cam: [.55, -1.65, .7], box: [[-1.9, 1.9], [-1.9, 1.9], [-1.75, .95]], sample: [{k: 0, c: -.75, w: .2}], panels: [txt`The law, and the weight $\cs{\Psi}$`, txt`Their product, and the smeared law`], frame, controls: [
  {id: 'k', kind: 'choice', label: txt`The field`, values: [txt`breaks the Gauss law`, txt`obeys it`], init: 0},
  {id: 'c', kind: 'range', label: txt`Move $\cs{\Psi}$`, min: -1.5, max: 1.5, step: .05, init: -.4, digits: 2},
  {id: 'w', kind: 'range', label: txt`Width $w$ of $\cs{\Psi}$`, min: .2, max: 2, step: .05, init: .6, digits: 2}]};
