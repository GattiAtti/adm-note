// A closed sheet: the three-sphere of radius a = 1 with one angle left out.  The part chi <= c is coloured; its edge S carries the energy E(c) = sin c (1 - cos c) in units of a/G_N.
const PI = Math.PI, TP = 2 * PI, lin = (a, b, n) => Array.from({length: n + 1}, (_, i) => a + (b - a) * i / n), ph = lin(0, TP, 96);
const at = (c, p, r = 1) => [r * Math.sin(c) * Math.cos(p), r * Math.sin(c) * Math.sin(p), r * Math.cos(c)], out = (c, p, l) => [l * Math.cos(c) * Math.cos(p), l * Math.cos(c) * Math.sin(p), -l * Math.sin(c)];
const part = (a, b, color, opacity) => { const g = lin(a, b, 40).map(c => ph.map(p => at(c, p))); return {type: 'surface', x: g.map(r => r.map(p => p[0])), y: g.map(r => r.map(p => p[1])), z: g.map(r => r.map(p => p[2])), color, opacity} };
const line = (cs, color, width) => { const x = [], y = [], z = []; for (const c of cs) { for (const p of c) { x.push(p[0]); y.push(p[1]); z.push(p[2]) } x.push(null); y.push(null); z.push(null) } return {type: 'scatter3d', mode: 'lines', x, y, z, line: {color, width}} };
function frame({c}) {
  const e = c * PI / 180, whole = c >= 180, T = [], L = {}, P = -.75;
  T.push(part(0, whole ? PI : e, '#7F77DD', .85)); if (!whole) T.push(part(e, PI, '#CECBF6', .22));
  T.push(line(lin(30, 150, 4).map(d => ph.map(p => at(d * PI / 180, p, 1.002))), '#B9B5EA', 1.5), line([lin(0, e, 40).map(x => at(x, P, 1.006))], '#444444', 4));
  L.p = {p: at(0, 0), t: tex`\chi=0`, d: [0, -18]}; L.c = {p: at(e / 2, P), t: tex`\chi_0`, d: [-20, 4]};
  if (!whole) { T.push(line([ph.map(p => at(e, p, 1.006))], '#993C1D', 6), ADMGL.solid({type: 'mesh3d', color: '#712B13', opacity: 1, a: lin(0, 7, 7).map(k => [...at(e, P + .45 + k * PI / 4, 1.01), ...out(e, P + .45 + k * PI / 4, .36), .014, .09])}));
    const q = P + .45, u = at(e, q, 1.01), v = out(e, q, .36); L.r = {p: u.map((a, i) => a + v[i]), t: tex`r^\alpha`, d: [18, 8]}; L.S = {p: at(e, P + 1.2), t: tex`S`, d: [16, -10]} }
  const E = whole ? 0 : Math.sin(e) * (1 - Math.cos(e)), M = .75 * (e - Math.sin(e) * Math.cos(e)), num = [];
  if (!whole) num.push([tex`a\,k_S`, (Math.abs(c - 90) < .01 ? 0 : 2 / Math.tan(e)).toFixed(2)]);
  num.push([tex`E(\chi_0)\,G_N/a`, E.toFixed(3)], [tex`E_{\text{matter}}\,G_N/a`, M.toFixed(3)]);
  return {traces: T, labels: L, num} }
return {small: true, cam: [.9, -1.5, .5], sample: [{c: 60}, {c: 180}], box: [[-1.15, 1.15], [-1.15, 1.15], [-1.1, 1.1]], frame, controls: [
  {id: 'c', kind: 'range', label: txt`Edge at the angle $\chi_0$ in degrees`, min: 10, max: 180, step: 1, init: 60, digits: 0, play: 9}]};
