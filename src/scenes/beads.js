//@hill
// Two beads, H = (px^2 + py^2)/2 + (x-y)^2/2 + l (px + py), on the constraint surface px = -py = p, drawn with the axes x, y, p.  r = x-y and p oscillate with the frequency sqrt 2; x+y = 2 c t + w sin 2t for l(t) = c + w cos 2t.
const W2 = Math.SQRT2, R0 = 1.3, P0 = .35, TM = 6, S0 = -2.6, SE = 3.5, rp = t => [R0 * Math.cos(W2 * t) + W2 * P0 * Math.sin(W2 * t), P0 * Math.cos(W2 * t) - R0 / W2 * Math.sin(W2 * t)], pt3 = (s, r, p) => [(s + r) / 2, (s - r) / 2, p], ST = -.2, sum = (c, w, t) => ST + 2 * c * t + w * Math.sin(2 * t), CX = 1.75;
function frame({c, w, t}) {
  const T = [], ts = (a, b, n = 160) => lin(a, b, n), at = (c, w, t) => pt3(sum(c, w, t), ...rp(t)), now = at(c, w, t), old = at(0, 0, t), [r, p] = rp(t), loop = ts(0, TP / W2, 90), l = c + w * Math.cos(2 * t);
  T.push(surf([[pt3(S0, -2, -1.4), pt3(S0, 2, -1.4)], [pt3(S0, -2, 1.4), pt3(S0, 2, 1.4)]], '#E9E7DF', .32), line([[pt3(S0, -2, 0), pt3(S0, 2, 0)], [pt3(S0, 0, -1.4), pt3(S0, 0, 1.4)]], '#B9B6A8', 2), line([loop.map(u => pt3(S0, ...rp(u)))], '#222222', 4));
  T.push(line(lin(0, 12, 12).slice(0, 12).map(i => { const q = rp(TP / W2 * i / 12); return [pt3(S0, ...q), pt3(SE, ...q)] }), '#C9C6BA', 2), line([[pt3(S0, r, p), pt3(SE, r, p)]], '#0F6E56', 6));
  T.push(line([ts(0, TM).map(u => at(0, 0, u))], '#9A9AA5', 3, 'dash'), line([ts(0, TM, 240).map(u => at(c, w, u))], '#A9C3DE', 3)); if (t > .01) T.push(line([ts(0, t, 200).map(u => at(c, w, u))], '#185FA5', 8));
  T.push(dots([at(0, 0, 0)], '#222222', 9), dots([old], '#77777F', 10), dots([now], '#185FA5', 12), dots([pt3(S0, r, p)], '#0F6E56', 10));
  return {traces: T, labels: {o: {p: pt3(SE, r, p), t: tex`\text{one state}`, d: [14, -10]}, s: {p: pt3(S0, -2, 1.4), t: tex`(\,\cx{x}-\cx{y},\ \ct{p}\,)`, d: [0, -12]}, a: {p: at(0, 0, 0), t: tex`t=0`, d: [-20, 14]}},
    num: [[tex`\cs{\lambda}`, f2(l)], [tex`\cx{x}`, f2(now[0])], [tex`\cx{y}`, f2(now[1])], [tex`\cx{x}-\cx{y}`, f3(now[0] - now[1])], [tex`\ct{p}`, f3(now[2])], [tex`H`, f3(now[2] ** 2 + (now[0] - now[1]) ** 2 / 2)]]} }
return {cam: [1.5, -.75, .55], box: [[-2.4, 3.4], [-2.4, 3.4], [-1.5, 1.5]], sample: [{c: .25, t: 6}, {c: -.25, t: 6}, {c: 0, t: 0}], frame, controls: [
  {id: 'c', kind: 'range', label: txt`Free function $\cs{\lambda}$: its mean`, min: -.15, max: .25, step: .01, init: .2, digits: 2},
  {id: 'w', kind: 'range', label: txt`Its oscillation`, min: 0, max: .6, step: .05, init: .3, digits: 2},
  {id: 't', kind: 'range', label: txt`Time $t$`, min: 0, max: 6, step: .02, init: 3.2, digits: 2, play: 8}]};
