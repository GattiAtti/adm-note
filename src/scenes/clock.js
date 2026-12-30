//@hill
// The ball with its own clock, m = 1 kg: C = p_t + p^2/2 + g z = 0 is drawn with the axes z, p, t.  Its flow is t' = N, z' = N p, p' = -N g; with the label u from 0 to 1, t = TE (u + b u (1-u)) and N = dt/du.
const gr = 9.81, TE = 1.2, KZ = .55, KP = .16, KT = 2, ZS = [.5, 1.75, 3], PS = [2, 5, 8], P = (z, p, t) => [KZ * (z - 1.4), KP * (p + .6), KT * t], flow = (z0, p0, t) => P(z0 + p0 * t - gr * t * t / 2, p0 - gr * t, t), X0 = [-2.75, 2.6], Y0 = [-1.75, 1.5];
const plate = t => [[[X0[0], Y0[0], KT * t], [X0[1], Y0[0], KT * t]], [[X0[0], Y0[1], KT * t], [X0[1], Y0[1], KT * t]]], edge = t => [[[X0[0], Y0[0], KT * t], [X0[1], Y0[0], KT * t], [X0[1], Y0[1], KT * t], [X0[0], Y0[1], KT * t], [X0[0], Y0[0], KT * t]]];
function frame({b, u}) {
  const T = [], time = u => TE * (u + b * u * (1 - u)), t = time(u), N = TE * (1 + b * (1 - 2 * u)), st = ZS.flatMap(z => PS.map(p => [z, p])), M = [1.75, 5], rest = st.filter(s => s[0] != M[0] || s[1] != M[1]), run = (s, a, c) => lin(a, c, 50).map(v => flow(...s, v));
  T.push(surf(plate(0), '#D3D0C4', .55), line(edge(0), '#8A8778', 3), line(edge(TE), '#C9C6BA', 2), surf(plate(t), '#7F77DD', .4), line(edge(t), '#4A429E', 4));
  T.push(line(rest.map(s => run(s, 0, TE)), '#B9B6A8', 3), line([run(M, 0, TE)], '#E9A58E', 4)); if (t > .005) T.push(line([run(M, 0, t)], '#D85A30', 8));
  T.push(dots(st.map(s => flow(...s, 0)), '#6B695F', 6), dots(rest.map(s => flow(...s, t)), '#6B695F', 7), dots(lin(0, 1, 10).map(v => flow(...M, time(v))), '#3C3489', 8), dots([flow(...M, t)], '#111111', 13));
  const q = M[1] - gr * t, z = M[0] + M[1] * t - gr * t * t / 2, E = M[1] ** 2 / 2 + gr * M[0];
  T.push(line([[[X0[0], Y0[0], 0], [X0[0], Y0[0], KT * TE + .15]]], '#8A8A8A', 3));
  return {traces: T, labels: {t: {p: [X0[0], Y0[0], KT * TE + .15], t: tex`t`, d: [0, -12]}, z: {p: [X0[1], Y0[0], 0], t: tex`\cx{z}`, d: [8, 12]}, p: {p: [X0[1], Y0[1], 0], t: tex`\ct{p}`, d: [14, 0]}, m: {p: flow(...M, TE), t: tex`\text{one state}`, d: [0, -14]}},
    num: [[tex`\cn{N}/\mathrm s`, f2(N)], [tex`t/\mathrm s`, f2(t)], [tex`\cx{z}/\mathrm m`, f2(z)], [tex`\ct{p}/\mathrm{kg\,m\,s^{-1}}`, f2(q)], [tex`p_t+H`, f3(-E + q * q / 2 + gr * z)]]} }
return {cam: [.9, -1.6, .55], box: [[-2.8, 2.7], [-1.8, 1.6], [-.05, 2.6]], frame, controls: [
  {id: 'b', kind: 'range', label: txt`Uneven labels: $b$`, min: -.9, max: .9, step: .05, init: .6, digits: 2},
  {id: 'u', kind: 'range', label: txt`Label $\tau$ along the curve`, min: 0, max: 1, step: .005, init: .55, digits: 2, play: 5}]};
