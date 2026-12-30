//@hill
// Step 2.  The unit normal and the tangent plane at any event of the fixed sheet, and a basis of the plane that depends on the labels.
const G = sheet(0);
function frame({u, v, c}) {
  const m = local(u, v), p = on(0, u, v), C = c * Math.PI / 180, l = .6, E1 = m.comb(l * Math.cos(C), l * Math.sin(C)), E2 = m.comb(-l * Math.sin(C), l * Math.cos(C)), nn = m.n.map(x => .8 * x), up = [0, 0, .012];
  const gl = []; for (const k of lin(-4, 4, 8)) for (const [a, b] of [[Math.cos(C), Math.sin(C)], [-Math.sin(C), Math.cos(C)]]) gl.push(lin(-2.6, 2.6, 60).map(s => { const x = u + s * a - .42 * k * b, y = v + s * b + .42 * k * a; return Math.max(Math.abs(x), Math.abs(y)) <= 1.7 ? on(0, x, y, .008) : [null, null, null] }));
  const T = [surf(G, '#7F77DD', .8), line(rim(0), '#4A429E', 3), line(gl, '#8D87D8', 2), surf(cone(p, .9), '#EF9F27', .16), surf(plane(m, add(p, up), .8), '#9A9A9A', .6), ...arrow(p, E1, '#444444'), ...arrow(p, E2, '#444444'), ...arrow(p, nn, '#3C3489', .028), dots([p], '#222222', 6)];
  return {traces: T, labels: {n: {p: add(p, nn), t: tex`\cn{N^\alpha}`, d: [-18, -12]}, a: {p: add(p, E1), t: tex`\ce{E_1^\alpha}`, d: [14, 12]}, b: {p: add(p, E2), t: tex`\ce{E_2^\alpha}`, d: [14, -8]}, S: {p: G[34][3], t: tex`\Sigma_t`, d: [20, 8]}},
    num: [[tex`\cn{N_\alpha N^\alpha}`, f3(ip(m.n, m.n))], [tex`\cn{N_\alpha}\ce{E_1^\alpha}`, f3(ip(m.n, E1))], [tex`\cn{N_\alpha}\ce{E_2^\alpha}`, f3(ip(m.n, E2))]]} }
return {cam: [1.0, -1.55, .6], box: [[-1.9, 1.9], [-1.9, 1.9], [-.25, 1.6]], frame, controls: [
  {id: 'u', kind: 'range', label: txt`Move the event, one way`, min: -1.2, max: 1.2, step: .05, init: .5, digits: 2},
  {id: 'v', kind: 'range', label: txt`and the other`, min: -1.2, max: 1.2, step: .05, init: -.55, digits: 2},
  {id: 'c', kind: 'range', label: txt`Turn the labels $y^a$ in degrees`, min: 0, max: 90, step: 5, init: 0, digits: 0}]};
