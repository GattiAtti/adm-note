//@hill
// Step 4.  One event p, several coordinate systems on the same sheets.  Orange: the curve of constant label through p and its tangent d/dt.  Every d/dt ends on the plane parallel to the tangent plane through the tip of N times the normal.
const P = [.5, -.55], m = local(...P), p = on(0, ...P), n = m.n, comb = m.comb, G = sheet(0);
function frame({N, s, d, c}) {
  const D = d * Math.PI / 180, C = c * Math.PI / 180, sx = s * Math.cos(D), sy = s * Math.sin(D), nn = n.map(x => N * x), tip = add(p, nn), sh = comb(sx, sy), dt = add(nn, sh), E1 = comb(.62 * Math.cos(C), .62 * Math.sin(C)), E2 = comb(-.62 * Math.sin(C), .62 * Math.cos(C)), end = add(p, dt), lift = [0, 0, .012];
  const T = [surf(G, '#7F77DD', .75), line(rim(0), '#4A429E', 3), surf(cone(p, .95), '#EF9F27', .16), surf(plane(m, add(p, lift), .8), '#9A9A9A', .55), surf(plane(m, tip, 1.25), '#D85A30', .16), line([plane(m, tip, 1.25)[4]], '#D85A30', 3), line([lin(-.7, 1.25, 40).map(u => { const x = p[0] + u * dt[0], y = p[1] + u * dt[1]; return on(u * N * m.q, x, y, .004) })], '#E58A66', 6),
    ...arrow(p, E1, '#444444'), ...arrow(p, E2, '#444444'), ...arrow(p, nn, '#3C3489', .028), ...arrow(tip, sh, '#0F6E56', .024), ...(s > .02 ? arrow(p, dt, '#D85A30', .028) : []), {type: 'scatter3d', mode: 'markers', x: [p[0]], y: [p[1]], z: [p[2]], marker: {color: '#222222', size: 6}}];
  const L = {n: {p: tip, t: s > .02 ? tex`\cn{N\,N^\alpha}` : tex`\cn{N\,N^\alpha}=\ct{(\partial_t)^\alpha}`, d: [-34, -10]}, a: {p: add(p, E1), t: tex`\ce{E_1^\alpha}`, d: [14, 12]}, b: {p: add(p, E2), t: tex`\ce{E_2^\alpha}`, d: [14, -8]}, S: {p: G[34][3], t: tex`\Sigma_t`, d: [20, 8]}, p: {p, t: tex`p`, d: [-12, 14]}};
  if (s > .02) { L.t = {p: end, t: tex`\ct{(\partial_t)^\alpha}`, d: [24, -12]}; L.s = {p: add(tip, sh.map(x => x / 2)), t: tex`\cs{E_a^\alpha N^a}`, d: [0, -20]} }
  return {traces: T, labels: L, num: [[tex`\cn{N}`, f3(N)], [tex`\cs{N^1}`, f3(sx * Math.cos(C) + sy * Math.sin(C))], [tex`\cs{N^2}`, f3(-sx * Math.sin(C) + sy * Math.cos(C))], [tex`g_{tt}=-N^2+N_aN^a`, f3(ip(dt, dt))], [tex`\cn{N_\alpha N^\alpha}`, f3(ip(n, n))]]} }
return {cam: [1.0, -1.55, .5], box: [[-1.75, 2.1], [-2.1, 1.75], [-.25, 1.75]], frame, controls: [
  {id: 's', kind: 'range', label: txt`Size of the shift`, min: 0, max: 1.2, step: .02, init: .6, digits: 2},
  {id: 'd', kind: 'range', label: txt`Its direction in degrees`, min: 0, max: 360, step: 5, init: 20, digits: 0},
  {id: 'c', kind: 'range', label: txt`Turn the labels $y^a$ in degrees`, min: 0, max: 90, step: 5, init: 0, digits: 0},
  {id: 'N', kind: 'range', label: txt`Lapse $\cn{N}$`, min: .5, max: 1.1, step: .02, init: .8, digits: 2}]};
