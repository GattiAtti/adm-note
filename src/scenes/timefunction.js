//@hill
// Flat space-time and the function t = T - a X: its sheets, a light cone, the normal, and an observer who moves with speed v.
const TS = [-.8, 0, .8];
function frame({a, v}) {
  const th = Math.atan(a), good = a < .999, col = good ? '#7F77DD' : '#B5B2AA', edge = good ? '#4A429E' : '#77746C', S = lin(-1.3, 1.3, 2), pt = (t, s, y) => [s * Math.cos(th), y, t + s * Math.sin(th)], T = [], L = {}, F = [tex`t=-0.8`, tex`t=0`, tex`t=0.8`];
  TS.forEach((t, i) => { T.push(surf(S.map(s => [-1.2, 0, 1.2].map(y => pt(t, s, y))), col, .5), line([[pt(t, -1.3, -1.2), pt(t, 1.3, -1.2), pt(t, 1.3, 1.2), pt(t, -1.3, 1.2), pt(t, -1.3, -1.2)]], edge, 3)); L['l' + i] = {p: pt(t, 1.3, 1.2), t: F[i], d: [30, 0]} });
  const o = [0, 0, 0], l = 1 / Math.hypot(1, v), n = 1 / Math.hypot(1, a), u = [v * l, 0, l], N = [a * n, 0, n], g = 1 / Math.sqrt(1 - v * v);
  T.push(surf(cone(o, .75), '#EF9F27', .3), line([[[-1.75 * v, 0, -1.75], [1.75 * v, 0, 1.75]]], '#222222', 6), ...arrow(o, u, '#222222', .026)); L.u = {p: u, t: tex`u^\alpha`, d: [18, -6]};
  if (good && Math.abs(a - v) > .12) { T.push(...arrow(o, N, '#3C3489', .026)); L.n = {p: N, t: tex`\cn{N^\alpha}`, d: a > v ? [20, 8] : [-20, 0]}; if (a > v) L.u.d = [-18, -6] }
  return {traces: T, labels: L, num: [[tex`g^{\alpha\beta}\partial_\alpha t\,\partial_\beta t=-1+a^2`, f3(a * a - 1)], [tex`u^\alpha\partial_\alpha t=\frac{1-av}{\sqrt{1-v^2}}`, f3(g * (1 - a * v))]]} }
return {cam: [.55, -1.85, .5], box: [[-1.7, 1.7], [-1.3, 1.3], [-1.9, 1.9]], frame, controls: [
  {id: 'a', kind: 'range', label: txt`Slope $a$ of the sheets`, min: 0, max: 1.4, step: .05, init: .5, digits: 2},
  {id: 'v', kind: 'range', label: txt`Speed $v$ of the observer`, min: -.9, max: .9, step: .05, init: 0, digits: 2}]};
