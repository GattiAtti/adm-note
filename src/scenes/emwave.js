//@hill
// Vacuum Maxwell field that depends on x and t only, in the gauge A_0 = 0: A = a(t,x) e_z with a = (1+s)/2 F(x-t) + (1-s)/2 F(x+t), F = exp(-x^2/w^2).  P = da/dt e_z, E = -P, B = curl A = -(da/dx) e_y.
const WI = .75, F0 = u => Math.exp(-u * u / WI ** 2), F1 = u => -2 * u / WI ** 2 * F0(u), XS = lin(-3.9, 3.9, 52), XF = lin(-4, 4, 200), YA = 2.3, YE = -2.3;
const rods = (L, color) => { const a = L.filter(([, d]) => Math.hypot(...d) > .035).map(([p, d]) => { const l = Math.hypot(...d); return [...p, ...d, .034, Math.min(.2, .45 * l)] }); return a.length ? [ADMGL.solid({type: 'mesh3d', a, color, opacity: 1})] : [] };
function frame({s, t}) {
  const r = (1 + s) / 2, l = (1 - s) / 2, a = x => r * F0(x - t) + l * F0(x + t), ax = x => r * F1(x - t) + l * F1(x + t), p = x => l * F1(x + t) - r * F1(x - t);
  const base = [YA, 0, YE].map(y => [[-4, y, 0], [4, y, 0]]), T = [line(base, '#8A8A8A', 3), line([[[-4, YA, 0], [-4, YE, 0]], [[4, YA, 0], [4, YE, 0]]], '#D5D3CB', 2)];
  T.push(line([XF.map(x => [x, YA, F0(x)])], '#9DB9D6', 3, 'dash'), line([XF.map(x => [x, YA, a(x)])], '#185FA5', 4), line([XF.map(x => [x, 0, p(x)])], '#D85A30', 4), line([XF.map(x => [x, YE, -p(x)])], '#E58A66', 4), line([XF.map(x => [x, YE - ax(x), 0])], '#A3237F', 4));
  T.push(...rods(XS.map(x => [[x, YA, 0], [0, 0, a(x)]]), '#185FA5'), ...rods(XS.map(x => [[x, 0, 0], [0, 0, p(x)]]), '#D85A30'), ...rods(XS.map(x => [[x, YE, 0], [0, 0, -p(x)]]), '#E58A66'), ...rods(XS.map(x => [[x, YE, 0], [0, -ax(x), 0]]), '#A3237F'));
  let en = 0, mo = 0; const n = 1200, h = 16 / n; for (let i = 0; i <= n; i++) { const x = -8 + h * i, u = p(x), v = ax(x); en += h * (u * u + v * v) / 2; mo -= h * u * v }          // E x B along x: E_z = -p, B_y = -a_x, so S_x = -E_z B_y = -p a_x
  return {traces: T, labels: {A: {p: [-4, YA, 0], t: tex`\cx{A_a}`, d: [-14, -16]}, P: {p: [-4, 0, 0], t: tex`\ct{\Pi^a}`, d: [-14, -16]}, E: {p: [-4, YE, 0], t: tex`\ct{E^a},\ \cy{B^a}`, d: [-22, -14]}, x: {p: [4, YE, 0], t: tex`x`, d: [14, 0]}},
    num: [[tex`t`, f2(t)], [tex`\text{energy}`, f3(en)], [tex`\text{momentum along }x`, f3(mo)]]} }
return {cam: [.75, -1.6, .85], box: [[-4.1, 4.1], [-3.6, 2.6], [-1.3, 1.3]], small: true, sample: [{s: 1, t: 0}, {s: 0, t: 2.8}, {s: 1, t: 2.8}, {s: -1, t: 2.8}], frame, controls: [
  {id: 's', kind: 'range', label: txt`The initial momentum: $s$`, min: -1, max: 1, step: .05, init: 1, digits: 2},
  {id: 't', kind: 'range', label: txt`Time $t$`, min: 0, max: 2.8, step: .01, init: 0, digits: 2, play: 4}]};
