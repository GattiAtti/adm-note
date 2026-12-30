//@hill
// The states of the two beads (orbits x - y = r, p fixed) and a gauge condition F = x cos a + y sin a = 0.  The cylinder is made of the orbits of one motion; the plane cuts it where s = x + y = r (sin a - cos a)/(sin a + cos a).
const W2 = Math.SQRT2, R0 = 1.25, P0 = .3, SM = 2.7, PZ = 1.35, rp = t => [R0 * Math.cos(W2 * t) + W2 * P0 * Math.sin(W2 * t), P0 * Math.cos(W2 * t) - R0 / W2 * Math.sin(W2 * t)], pt3 = (s, r, p) => [(s + r) / 2, (s - r) / 2, p], PER = TP / W2;
function frame({a, t}) {
  const b = a * Math.PI / 180, C = Math.cos(b), S = Math.sin(b), D = C + S, sing = Math.abs(D) < 1e-6, k = sing ? 0 : (S - C) / D, loop = lin(0, PER, 96), T = [], [r, p] = rp(t), dir = [-S, C];
  // the part of the plane inside |x + y| <= SM, |x - y| <= SM
  const cut = SM / Math.max(Math.abs(dir[0] + dir[1]), Math.abs(dir[0] - dir[1])), q = [-cut, cut].map(u => [u * dir[0], u * dir[1]]);
  T.push(surf(loop.map(u => [pt3(-SM, ...rp(u)), pt3(SM, ...rp(u))]), '#D3D0C4', .4), line(lin(0, 16, 16).slice(0, 16).map(i => { const v = rp(PER * i / 16); return [pt3(-SM, ...v), pt3(SM, ...v)] }), '#A7A498', 2), line([-SM, SM].map(s => loop.map(u => pt3(s, ...rp(u)))), '#8A8778', 3));
  T.push(surf([[[...q[0], -PZ], [...q[1], -PZ]], [[...q[0], PZ], [...q[1], PZ]]], '#D9A441', .5), line([[[...q[0], -PZ], [...q[1], -PZ], [...q[1], PZ], [...q[0], PZ], [...q[0], -PZ]]], '#8A6212', 3), line([[pt3(-SM, r, p), pt3(SM, r, p)]], '#0F6E56', 6));
  const L = {F: {p: [...q[1], PZ], t: tex`F=0`, d: [0, -14]}, o: {p: pt3(SM, r, p), t: tex`\text{one state}`, d: [10, -12]}};
  if (!sing) { const g = loop.map(u => { const v = rp(u), s = k * v[0]; return Math.abs(s) <= SM ? pt3(s, ...v) : [null, null, null] }); T.push(line([g], '#185FA5', 7)); if (Math.abs(k * r) <= SM) T.push(dots([pt3(k * r, r, p)], '#111111', 13)) }
  return {traces: T, labels: L, num: [[tex`\{F,G\}`, f3(D)], [tex`\cs{\lambda}`, sing ? '—' : f3(p * k)], [tex`\{\cx{x},\ct{p}\}_D`, sing ? '—' : f3(S / D)], [tex`\{\cx{x}-\cx{y},\ct{p}\}_D`, sing ? '—' : f3(1)]]} }
return {cam: [1.5, -.8, .7], box: [[-2.7, 2.7], [-2.7, 2.7], [-1.45, 1.45]], frame, controls: [
  {id: 'a', kind: 'range', label: txt`Turn the gauge condition: $\alpha$ in degrees`, min: 0, max: 175, step: 5, init: 45, digits: 0},
  {id: 't', kind: 'range', label: txt`Time $t$`, min: 0, max: 4.44, step: .02, init: .6, digits: 2, play: 5}]};
