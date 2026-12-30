//@hill
// Why the bracket is a slope.  A thin line of electric flux phi from P to Q has the divergence phi (delta_P - delta_Q), so it changes G[Psi] by phi (Psi(P) - Psi(Q)).
const R = 1.8, G1 = lin(-R, R, 48), C1 = [-.45, .35], H = 1.25, S2 = 1.1, Ps = (x, y) => H * Math.exp(-((x - C1[0]) ** 2 + (y - C1[1]) ** 2) / S2), dP = (x, y) => [-2 * (x - C1[0]) / S2 * Ps(x, y), -2 * (y - C1[1]) / S2 * Ps(x, y)], LO = -1.85;
const sq = z => [[[-R, -R, z], [R, -R, z], [R, R, z], [-R, R, z], [-R, -R, z]]];
function frame({a, l, x}) {
  const b = a * Math.PI / 180, e = [Math.cos(b), Math.sin(b)], P = [x, -.35], Q = [P[0] + l * e[0], P[1] + l * e[1]], hp = Ps(...P), hq = Ps(...Q), g = dP(...P), T = [], z = LO, up = (p, h) => [...p, z + h];
  T.push(surf([[[-R, -R, 0], [-R, R, 0]], [[R, -R, 0], [R, R, 0]]], '#E9E7DF', .35), line(sq(0), '#B9B6A8', 3), surf(G1.map(X => G1.map(Y => [X, Y, z + Ps(X, Y)])), '#5BAA92', .8), line([...lin(-R, R, 9).map(A => G1.map(B => [A, B, z + Ps(A, B)])), ...lin(-R, R, 9).map(A => G1.map(B => [B, A, z + Ps(B, A)]))], '#0F6E56', 1.5));
  T.push(line([[[...P, 0], up(P, hp)]], '#B8441E', 5), line([[[...Q, 0], up(Q, hq)]], '#185FA5', 5), line([lin(0, 1, 30).map(s => { const q = [P[0] + s * l * e[0], P[1] + s * l * e[1]]; return up(q, Ps(...q) + .015) })], '#111111', 6));
  T.push(line([[up(P, hp), up(Q, hp)]], '#8A8778', 4, 'dash'), line([[up(Q, hp), up(Q, hq)]], '#A3237F', 9));
  T.push(...arrow([...P, .03], [l * e[0], l * e[1], 0], '#D85A30', .035), ...arrow([...P, .02], [.75 * g[0], .75 * g[1], 0], '#185FA5', .028), dots([[...P, .03], up(P, hp)], '#B8441E', 11), dots([[...Q, .03], up(Q, hq)], '#185FA5', 11));
  return {traces: T, labels: {P: {p: [...P, 0], t: tex`P`, d: [-10, 16]}, Q: {p: [...Q, 0], t: tex`Q`, d: [12, 14]}, h: {p: up(C1, H), t: tex`\cs{\Psi}`, d: [-22, 10]}},
    num: [[tex`\cs{\Psi}(P)`, f3(hp)], [tex`\cs{\Psi}(Q)`, f3(hq)], [tex`\delta G/\phi=\cs{\Psi}(P)-\cs{\Psi}(Q)`, f3(hp - hq)], [tex`-\delta G/(\phi\,\ell)`, f3((hq - hp) / l)], [tex`e^a\partial_a\cs{\Psi}\ \text{at }P`, f3(e[0] * g[0] + e[1] * g[1])]]} }
return {cam: [.75, -1.6, .75], box: [[-1.9, 1.9], [-1.9, 1.9], [-1.9, .15]], frame, controls: [
  {id: 'a', kind: 'range', label: txt`Direction of the poke, in degrees`, min: 0, max: 360, step: 5, init: 20, digits: 0},
  {id: 'l', kind: 'range', label: txt`Length $\ell$ of the poke`, min: .05, max: 1.1, step: .05, init: .9, digits: 2},
  {id: 'x', kind: 'range', label: txt`Move the point $P$`, min: -.65, max: .65, step: .05, init: 0, digits: 2}]};
