//@hill
// Step 3.  The same sheets with four different systems of labels.  Each label is carried from sheet to sheet by dX/dt = V(X); the grid on the moving sheet is the image of the grid on the first one.
const V = [(x, y) => [0, 0], (x, y) => { const m = local(x, y); return [m.g[0] / m.q ** 2, m.g[1] / m.q ** 2] }, (x, y) => [-.55 * y, .55 * x], (x, y) => [.35, .22]], END = 1.5, M = 30, LAT = lin(-1, 1, 4), MARK = [.5, -.5], memo = {};
function path(k, a) { const id = k + ',' + a; if (memo[id]) return memo[id]; const h = END / M, r = [a]; for (let i = 0; i < M; i++) { const [x, y] = r[i], s = (x, y) => V[k](x, y), a1 = s(x, y), a2 = s(x + h / 2 * a1[0], y + h / 2 * a1[1]), a3 = s(x + h / 2 * a2[0], y + h / 2 * a2[1]), a4 = s(x + h * a3[0], y + h * a3[1]); r.push([0, 1].map(j => r[i][j] + h / 6 * (a1[j] + 2 * a2[j] + 2 * a3[j] + a4[j]))) } return memo[id] = r }
const at = (r, t) => { const u = t / END * M, i = Math.min(M - 1, Math.floor(u)), w = u - i; return [0, 1].map(j => r[i][j] * (1 - w) + r[i + 1][j] * w) };
function frame({k, t}) {
  const T = [surf(sheet(0), '#7F77DD', .5), surf(sheet(END), '#7F77DD', .16), line([...rim(0), ...rim(END)], '#4A429E', 3), surf(sheet(t), '#7F77DD', .55), line(rim(t), '#4A429E', 3)], g = (s, o) => { const R = []; for (const a of LAT) { R.push(lin(-1, 1, 20).map(b => on(s, ...at(path(k, [a, b]), s), o)), lin(-1, 1, 20).map(b => on(s, ...at(path(k, [b, a]), s), o))) } return R };
  T.push(line(g(0, .008), '#A9A4E6', 2), line(g(t, .01), '#444444', 3)); const cu = [], d = []; for (const a of LAT) for (const b of LAT) { const r = path(k, [a, b]), n = Math.max(2, Math.ceil(t / END * M)); if (a != MARK[0] || b != MARK[1]) cu.push(lin(0, t, n).map(s => on(s, ...at(r, s), .01))); d.push(on(t, ...at(r, t), .015)) }
  const r = path(k, MARK), q = at(r, t), e = on(t, ...q, .015); T.push(line(cu, '#E9A58E', 4), dots(d, '#8A3A18', 4), line([lin(0, t, 30).map(s => on(s, ...at(r, s), .012))], '#C2410C', 11), dots([e], '#111111', 9));
  const m = local(...q), v = V[k](...q), sh = [v[0] - m.g[0] / m.q ** 2, v[1] - m.g[1] / m.q ** 2], s3 = [...sh, m.g[0] * sh[0] + m.g[1] * sh[1]];
  return {traces: T, labels: {e: {p: e, t: tex`p`, d: [14, -12]}, S: {p: on(0, 1.7, -1.2), t: tex`\Sigma_0`, d: [22, 6]}, S1: {p: on(END, 1.7, -1.2), t: tex`\Sigma_{1.5}`, d: [28, 0]}},
    num: [[tex`\text{new address of }p:\ t`, f2(t)], [tex`y'^1`, f2(MARK[0])], [tex`y'^2`, f2(MARK[1])], [tex`\text{old address: }t`, f2(t)], [tex`y^1`, f2(q[0])], [tex`y^2`, f2(q[1])], [tex`\cn{N}`, f3(m.N)], [tex`\text{size of the }\cs{\text{shift}}`, f3(Math.sqrt(Math.max(0, ip(s3, s3))))]]} }
return {cam: [1.05, -1.5, .6], box: [[-1.8, 1.8], [-1.8, 1.8], [-.05, 2.1]], frame, controls: [
  {id: 'k', kind: 'choice', label: txt`New labels`, values: [txt`the old ones`, txt`along the normals`, txt`rotating`, txt`drifting`], init: 2},
  {id: 't', kind: 'range', label: txt`Time $t$`, min: 0, max: 1.5, step: .01, init: 1.1, digits: 2, play: 3}]};
