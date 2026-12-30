//@hill
// Step 1.  A family of sheets, without coordinates.  A sheet sweeps through space-time; the numbers written on the sheets may be changed without moving any of them.
const LV = [0, .5, 1, 1.5], name = [t => null, t => t.toFixed(1), t => (Math.exp(t) - 1).toFixed(2)];
function frame({s, k}) {
  const T = []; LV.forEach((t, i) => T.push(surf(sheet(t), '#7F77DD', .34), line(rim(t), '#4A429E', 3))); T.push(surf(sheet(s), '#D9A441', .85), line(rim(s), '#8A6212', 4));
  const L = {}, F = [[], [tex`t=0`, tex`t=0.5`, tex`t=1`, tex`t=1.5`], [tex`t'=0`, tex`t'=0.65`, tex`t'=1.72`, tex`t'=3.48`]][k]; LV.forEach((t, i) => { if (F.length) L['l' + i] = {p: on(t, 1.7, -1.2), t: F[i], d: [32, 4]} });
  return {traces: T, labels: L, num: k == 0 ? [] : k == 1 ? [[tex`t\text{ of the moving sheet}`, f3(s)]] : [[tex`t'\text{ of the moving sheet}`, f3(Math.exp(s) - 1)]]} }
return {cam: [1.1, -1.5, .45], box: [[-1.8, 1.8], [-1.8, 1.8], [-.05, 2.1]], frame, controls: [
  {id: 's', kind: 'range', label: txt`Sweep through the sheets`, min: 0, max: 1.5, step: .01, init: .25, digits: 2, play: 3},
  {id: 'k', kind: 'choice', label: txt`Numbers`, values: [txt`none`, txt`$t$`, txt`$t'=e^t-1$`], init: 0}]};
