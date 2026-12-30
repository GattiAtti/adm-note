//@hill
// Flat space-time and the time function t = T + 1 - sqrt(1 + r^2).  Its sheets are spacelike everywhere, but the light ray X = T never reaches t = 1.  One half of each sheet is cut away.
const TS = [0, .5, 1, 1.5], RM = 3, h = r => Math.sqrt(1 + r * r) - 1, at = (t, r, p) => [r * Math.cos(p), r * Math.sin(p), t + h(r)], A = lin(0, Math.PI, 40), RR = lin(0, RM, 24);
function frame({s}) {
  const T = [], L = {}, F = [tex`t=0`, tex`t=0.5`, tex`t=1`, tex`t=1.5`], e = [s, -.02, s];
  TS.forEach((t, i) => { T.push(surf(RR.map(r => A.map(p => at(t, r, p))), '#7F77DD', .38), line([[...RR].reverse().map(r => at(t, r, Math.PI)).concat(RR.map(r => at(t, r, 0))), A.map(p => at(t, RM, p))], t == 1 ? '#3C3489' : '#7F77DD', t == 1 ? 6 : 3)); L['l' + i] = {p: at(t, RM, Math.PI), t: F[i], d: [-30, 0]} });
  T.push(line([[[0, -.02, 0], [RM + .3, -.02, RM + .3]]], '#E8C27A', 3), line([[[0, -.02, 0], e]], '#C07A0A', 8), line([[[0, -.02, -.2], [0, -.02, 3.3]]], '#222222', 4), dots([e], '#C07A0A', 7)); L.r = {p: e, t: tex`X=T`, d: [30, 12]};
  return {traces: T, labels: L, num: [[tex`T`, f3(s)], [tex`t\text{ on the light ray}`, f3(s - h(s))]]} }
return {cam: [.25, -2.0, .55], box: [[-3.1, 3.4], [-.1, 3.1], [-.3, 3.8]], frame, controls: [
  {id: 's', kind: 'range', label: txt`Follow the light ray`, min: 0, max: 3, step: .05, init: 1, digits: 2, play: 4}]};
