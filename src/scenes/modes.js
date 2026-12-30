//@hill
// One wave with wave vector k, |k| = 1: P(y) = p cos(k.y), A(y) = a cos(k.y).  Left: the space of the vectors p, Gauss law k.p = 0.  Right: the space of the vectors a, gauge changes a -> a + lambda k.
const LEN = .8, RD = 1.15, OFF = 50 * Math.PI / 180, cr = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]], sc = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2], mul = (s, v) => v.map(x => s * x);
function frame({th, ph, l, s}) {
  const b = th * Math.PI / 180, k = [Math.sin(b), 0, Math.cos(b)], e1 = [Math.cos(b), 0, -Math.sin(b)], e2 = [0, 1, 0], at = (u, v, w = 0) => [0, 1, 2].map(i => u * e1[i] + v * e2[i] + w * k[i]);
  const disc = lin(0, 1, 6).map(r => lin(0, TP, 48).map(a => at(RD * r * Math.cos(a), RD * r * Math.sin(a)))), ring = line([disc[6]], '#8D87D8', 3), F = ph * Math.PI / 180, p = at(LEN * Math.cos(F), LEN * Math.sin(F), s), a0 = at(LEN * Math.cos(F + OFF), LEN * Math.sin(F + OFF)), a = add(a0, mul(l, k)), O = [0, 0, 0], kv = arrow(O, mul(1.25, k), '#444444', .02), good = Math.abs(s) < .01;
  const L = () => ({k: {p: mul(1.25, k), t: tex`k_a`, d: [12, -8]}});
  const one = {traces: [surf(disc, good ? '#F0B79E' : '#D9D6CC', .7), ring, ...kv, ...arrow(O, p, good ? '#D85A30' : '#8A8A8A', .03), ...(good ? [] : [line([[at(LEN * Math.cos(F), LEN * Math.sin(F)), p]], '#222222', 4, 'dash')]), dots([O], '#222222', 6)], labels: {...L(), p: {p, t: tex`\ct{p^a}`, d: [14, -8]}}, num: [[tex`k_a\ct{p^a}`, f3(sc(k, p))]]};
  const base = [[0, 0]]; for (const [r, n] of [[.45, 6], [.9, 12]]) for (let i = 0; i < n; i++) base.push([r * Math.cos(TP * i / n), r * Math.sin(TP * i / n)]);
  const two = {traces: [surf(disc, '#A9C3DE', .6), ring, ...kv, line(base.map(([u, v]) => [at(u, v, -1.05), at(u, v, 1.05)]), '#B9B6A8', 2), line([[add(a0, mul(-1.2, k)), add(a0, mul(1.2, k))]], '#0F6E56', 6), ...arrow(O, a, '#185FA5', .03), dots([a0], '#0F6E56', 9), dots([O], '#222222', 6)], labels: {...L(), a: {p: a, t: tex`\cx{q_a}`, d: [14, -8]}}, num: [[tex`k^a\cx{q_a}`, f3(sc(k, a))], [tex`|\epsilon^{abc}k_b\cx{q_c}|`, f3(Math.hypot(...cr(k, a)))]]};
  return {panels: [one, two], num: []} }
return {cam: [1.1, -1.5, .75], box: [[-1.5, 1.5], [-1.3, 1.3], [-1.4, 1.4]], sample: [{th: 0, l: 1}, {th: 60, l: -1}, {th: 60, l: 1}], panels: [txt`The momentum $\ct{p^a}$: a plane is allowed`, txt`The field $\cx{q_a}$: a line is one state`], frame, controls: [
  {id: 'th', kind: 'range', label: txt`Tilt of $k_a$ in degrees`, min: 0, max: 60, step: 1, init: 20, digits: 0},
  {id: 'ph', kind: 'range', label: txt`Turn $\ct{p^a}$ and $\cx{q_a}$ in degrees`, min: 0, max: 360, step: 5, init: 300, digits: 0},
  {id: 's', kind: 'range', label: txt`Break the Gauss law: $k_a\ct{p^a}$`, min: -1, max: 1, step: .05, init: 0, digits: 2},
  {id: 'l', kind: 'range', label: txt`Change the gauge: $\lambda$`, min: -1, max: 1, step: .05, init: .5, digits: 2}]};
