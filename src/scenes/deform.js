//@hill
// Two pushes of a flat sheet in flat space-time: a lift, e = c, and a tilt, e = chi x, along the normal of the sheet at that moment.  Left: lift first.  Right: tilt first.
const XX = 1.5, YY = 1.2, xs = lin(-XX, XX, 6), ys = lin(-YY, YY, 4), clamp = v => Math.max(0, Math.min(1, v));
const place = (o, u, c, k) => { const s = clamp(u), t = clamp(u - 1), b = k * (o ? s : t), l = c * (o ? t : s), n = o ? [Math.sinh(b), Math.cosh(b)] : [0, 1]; return {b, at: (x, y) => [x * Math.cosh(b) + l * n[0], y, x * Math.sinh(b) + l * n[1]]} };
const quad = at => [[at(-XX, -YY), at(-XX, YY)], [at(XX, -YY), at(XX, YY)]], edges = at => [[at(-XX, -YY), at(XX, -YY), at(XX, YY), at(-XX, YY), at(-XX, -YY)]], net = at => [...xs.map(x => [at(x, -YY), at(x, YY)]), ...ys.map(y => [at(-XX, y), at(XX, y)])];
function panel(o, u, c, k) {
  const T = [], S = place(o, u, c, k), Z = place(o, 0, c, k), E = place(1 - o, 2, c, k), M = place(o, 1, c, k), F = place(o, 2, c, k), n = [Math.sinh(S.b), 0, Math.cosh(S.b)], done = u > 1.995, tilt = o ? u < 1 : u >= 1;
  T.push(surf(quad(Z.at), '#D3D0C4', .5), line(edges(Z.at), '#8A8778', 3), line(net(Z.at), '#C9C6BA', 1.5)); if (u > 1) T.push(line(edges(M.at), '#BDB8F0', 3));
  T.push(surf(quad(S.at), '#7F77DD', .5), line(net(S.at), '#4A429E', 2.5), line(edges(S.at), '#4A429E', 4));
  if (!done) for (const x of xs) for (const y of [-YY, 0, YY]) { const e = tilt ? k * x : c, d = .55 * e; T.push(...arrow(S.at(x, y), n.map(v => v * d), '#534AB7', .018)) }
  T.push(line([lin(0, Math.min(u, 2), 40).map(v => place(o, v, c, k).at(0, 0))], '#111111', 6), dots([Z.at(0, 0)], '#8A8778', 9), dots([S.at(0, 0)], '#111111', 12));
  if (done) { T.push(line(edges(E.at), '#8A8778', 2, 'dash'), dots([E.at(0, 0)], '#0F6E56', 11)); const a = place(0, 2, c, k).at(0, 0), b = place(1, 2, c, k).at(0, 0); T.push(...arrow(a, b.map((v, i) => v - a[i]), '#0F6E56', .035)) }
  return {traces: T, labels: {s: {p: Z.at(XX, -YY), t: tex`\Sigma`, d: [14, 12]}, p: {p: S.at(0, 0), t: tex`p`, d: [-14, -12]}}, num: []} }
function frame({c, k, u}) {
  const a = place(0, 2, c, k).at(0, 0), b = place(1, 2, c, k).at(0, 0), d = [b[0] - a[0], 0, b[2] - a[2]], n = [Math.sinh(k), 0, Math.cosh(k)], t = [Math.cosh(k), 0, Math.sinh(k)];
  return {panels: [panel(0, u, c, k), panel(1, u, c, k)], num: [[tex`\text{gap along the sheet}`, f3(ip(d, t))], [tex`h^{ab}(\varepsilon_1\partial_b\varepsilon_2-\varepsilon_2\partial_b\varepsilon_1)`, f3(c * k)], [tex`\text{gap along the normal}`, f3(-ip(d, n))]]} }
return {cam: [.35, -1.75, .45], box: [[-2.1, 2.1], [-1.35, 1.35], [-1.05, 2.05]], sample: [{u: 2}, {u: .5}, {u: 1.5}], panels: [txt`First lift ($\cn{\varepsilon_1}$), then tilt ($\cn{\varepsilon_2}$)`, txt`First tilt ($\cn{\varepsilon_2}$), then lift ($\cn{\varepsilon_1}$)`], frame, controls: [
  {id: 'u', kind: 'range', label: txt`Carry out the pushes`, min: 0, max: 2, step: .01, init: 2, digits: 2, play: 5},
  {id: 'c', kind: 'range', label: txt`Lift $\cn{\varepsilon_1}=c$`, min: .1, max: 1, step: .05, init: .8, digits: 2},
  {id: 'k', kind: 'range', label: txt`Tilt $\cn{\varepsilon_2}=\chi\,y^1$`, min: -.6, max: .6, step: .05, init: .45, digits: 2}]};
