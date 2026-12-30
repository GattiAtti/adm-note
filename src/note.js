/* Runtime of the figures.  A scene file calls SCENE(name, formulas, scene, letter shapes).
   scene = {controls, cam, frames, T}      frames computed beforehand (packed by pack.py), or
           {controls, cam, box, frame(v)}  frame computed here from the control values v.
   A frame is {traces, labels: {k: {p:[x,y,z], t:formula, d:[dx,dy]}}, num: [[formula, text], ...]}; the traces are explained in gl.js, which draws them.
   A scene with panels: [title, ...] shows several diagrams side by side; its frame is {panels: [frame, ...], num}, and all diagrams share the controls and the camera.
   A scene with parts = n keeps the frames of each value of its first control in a file of its own, name-0.js, name-1.js, ..., which is loaded when the value is chosen. */
(() => {
const S = {}, wait = {}, F = {}, figs = [], files = {};
const el = (t, c, h) => { const e = document.createElement(t); if (c) e.className = c; if (h != null) e.innerHTML = h; return e };
let ink; const shapes = g => { if (!ink) { const s = el('div', '', '<svg width="0" height="0" style="position:absolute" aria-hidden="true"><defs></defs></svg>').firstChild; document.body.append(s); ink = s.firstChild } for (const [k, d] of Object.entries(g || {})) if (!document.getElementById(k)) { const p = document.createElementNS('http://www.w3.org/2000/svg', 'path'); p.id = k; p.setAttribute('d', d); ink.append(p) } };
window.SCENE = (n, tex, s, g) => { shapes(g); Object.assign(F, tex); S[n] = s };
window.PART = (n, i, s) => { const o = S[n]; o.part[i] = s };
const script = src => files[src] ||= new Promise((ok, no) => { const e = el('script'); e.src = src; e.onload = ok; e.onerror = () => { delete files[src]; no(new Error('cannot load ' + src)) }; document.head.append(e) });
const need = n => script('scenes/' + n + '.js');
function math(k) { const [vb, w, h, d, inner, alt] = F[k], s = el('span', 'mm', `<svg class="m" role="img" viewBox="${vb}" style="width:${w}em;height:${h + d}em;vertical-align:${-d}em">${inner}</svg>`); s.firstChild.setAttribute('aria-label', alt); return s }
const fillMath = e => { e.querySelectorAll('i[data-m]').forEach(i => i.replaceWith(math(i.dataset.m))); return e };

/* ---- unpacking the models computed beforehand: the inverse of pack.py ---- */
const AT = new Int16Array(128).fill(-1); { let n = 0; for (let c = 35; c < 127; c++) if (!'\\<`$&'.includes(String.fromCharCode(c))) AT[c] = n++ } const LOW = 64, HIGH = 87 - LOW;
function block(t, r, c) {
  const a = new Int32Array(r * c), p = +t[0], q = +t[1]; let n = 0, hi = -1; for (let i = 2; i < t.length; i++) { const k = AT[t.charCodeAt(i)]; if (k >= LOW) hi = (hi + 1) * HIGH + k - LOW; else { const v = (hi + 1) * LOW + k; hi = -1; a[n++] = v & 1 ? -(v + 1) / 2 : v / 2 } }
  for (let s = 0; s < q; s++) for (let i = 0; i < r; i++) for (let j = 1; j < c; j++) a[i * c + j] += a[i * c + j - 1];
  for (let s = 0; s < p; s++) for (let i = c; i < r * c; i++) a[i] += a[i - c];
  return Float64Array.from(a, v => v / 1e4) }
function open(t) {
  if (t.type == 'mesh3d') return ADMGL.solid(t); if (t.type == 'surface') { const [r, c] = t.n, o = {...t}; for (const k of 'xyz') o[k] = block(t[k], r, c); if (t.c) o.surfacecolor = block(t.c, r, c); return o }
  const o = {...t}, L = t.l || Array(t.n[0]).fill(t.n[1]), all = L.reduce((a, b) => a + b, 0); if (t.mode == 'markers') { for (const k of 'xyz') o[k] = block(t[k], 1, all); return o }
  for (const k of 'xyz') { const a = t.l ? block(t[k], 1, all) : block(t[k], ...t.n), b = new Float64Array(all + L.length).fill(NaN); let i = 0, j = 0; for (const n of L) { b.set(a.subarray(i, i + n), j); i += n; j += n + 1 } o[k] = b } return o }
function unpack(s, f) { if (f.ready) return f; s.done ||= []; f.traces = f.traces.map(i => s.done[i] ||= open(s.T[i])); if (f.colours) { const w = f.traces.find(t => t.meta); f.colours = f.colours.map(c => block(c, ...w.n)) } f.ready = 1; return f }

window.unpackFrame = unpack;                                              // for test_page.js

/* ---- the camera ---- */
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2], cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]], unit = a => a.map(x => x / Math.hypot(...a));
const flat = a => Array.isArray(a[0]) ? a.flat() : a;
function points(fr) { const r = []; for (let t of fr.panels ? fr.panels.flatMap(p => p.traces) : fr.traces) { const x = flat(t.x), y = flat(t.y), z = flat(t.z), k = Math.max(1, x.length / 150 | 0); for (let i = 0; i < x.length; i += k) if (x[i] != null && x[i] === x[i]) r.push([x[i], y[i], z[i]]) } return r }
function boxOf(p) { const b = [[1e9, -1e9], [1e9, -1e9], [1e9, -1e9]]; for (const q of p) for (let k = 0; k < 3; k++) { b[k][0] = Math.min(b[k][0], q[k]); b[k][1] = Math.max(b[k][1], q[k]) } return b.map(([l, m]) => [l - .03, m + .03]) }
/* smallest distance along the chosen direction at which every point lies in the pane */
function fit(pts, box, dir, w, h) {
  const f = 1 / Math.tan(Math.PI / 8), A = [f * h / w, f], g = Math.cbrt(box.reduce((m, r) => m * (r[1] - r[0]), 1)), b = unit(dir), r = unit(cross([0, 0, 1], b)), u = cross(b, r);
  const q = pts.map(a => { const z = a.map((x, k) => (x - (box[k][0] + box[k][1]) / 2) / g); return [dot(r, z), dot(u, z), dot(b, z)] });
  const span = (k, D) => { let l = -1e9, m = 1e9; for (const a of q) { const t = (D - a[2]) * .9 / A[k]; l = Math.max(l, a[k] - t); m = Math.min(m, a[k] + t) } return [l, m] };
  let lo = 0, hi = 30; for (let n = 0; n < 45; n++) { const D = (lo + hi) / 2, ok = q.every(a => D - a[2] > .05) && [0, 1].every(k => { const [l, m] = span(k, D); return l <= m }); ok ? hi = D : lo = D }
  const x = span(0, hi), y = span(1, hi), c = [0, 1, 2].map(k => r[k] * (x[0] + x[1]) / 2 + u[k] * (y[0] + y[1]) / 2), e = c.map((v, k) => v + b[k] * hi), O = a => ({x: a[0], y: a[1], z: a[2]}); return {eye: O(e), center: O(c)} }

class Fig {
  constructor(e) { this.e = e; this.name = e.dataset.scene; this.stage = e.querySelector('.stage'); const c = el('canvas', 'plot'); this.stage.prepend(c); this.views = [this.pane(c, e.querySelector('.ov'))]; this.state = 'idle' }
  pane(c, ov, num) { return {c, ov, num, im: [], gl: ADMGL.view(c)} }
  async open() {
    if (this.state == 'open' && this.asleep) { this.asleep = 0; this.paint(); return } if (this.state != 'idle') return; this.state = 'loading';
    try { await need(this.name); if (!this.s) this.build(); if (this.s.parts) await this.part(); this.e.querySelector('.wait')?.remove(); this.state = 'open'; this.draw(true) } catch (x) { this.fail(x.message) } }
  fail(m) { this.state = 'failed'; const w = this.e.querySelector('.wait') || this.stage.appendChild(el('p', 'wait')); w.textContent = 'This model could not be shown: ' + m }
  /* far from the screen: give the memory of the graphics card and of the picture back */
  sleep() { if (this.state != 'open' || this.asleep) return; this.asleep = 1; for (const w of this.views) { w.gl.release(); w.c.width = w.c.height = 1 } }
  part() { const i = this.v[this.s.controls[0].id]; return this.s.part[i] ? null : script(`scenes/${this.name}-${i}.js`) }
  build() {
    const s = this.s = S[this.name], c = this.e.querySelector('.ctl'); this.v = {}; this.pre = !s.frame; if (s.parts) s.part ||= [];
    if (s.panels) { this.stage.classList.add('multi'); this.stage.replaceChildren(); this.views = s.panels.map(t => { const c = el('div', 'cell'), a = el('div', 'pane'), w = this.pane(el('canvas', 'plot'), el('div', 'ov'), el('div', 'pnum')); a.append(w.c, w.ov); c.append(fillMath(el('p', 'ph', t)), a, w.num); this.stage.append(c); return w }) }
    for (const q of s.controls || []) {
      this.v[q.id] = q.init; const id = this.name + '-' + q.id, w = el('div', 'c');
      if (q.kind == 'choice') { w.setAttribute('role', 'group'); w.append(fillMath(el('span', 'l', q.label))); q.values.forEach((t, i) => { const b = fillMath(el('button', '', t)); b.type = 'button'; b.setAttribute('aria-pressed', i == q.init); b.onclick = () => { this.v[q.id] = i; w.querySelectorAll('button').forEach((x, j) => x.setAttribute('aria-pressed', j == i)); this.draw(!!q.refit) }; w.append(b) }) }
      else if (q.kind == 'check') { const l = fillMath(el('label', 'l', q.label)), b = el('input'); b.type = 'checkbox'; b.id = id; b.checked = !!q.init; b.onchange = () => { this.v[q.id] = +b.checked; this.draw() }; l.prepend(b); w.append(l) }
      else { const l = fillMath(el('label', 'l', q.label)), b = el('input'), o = el('output'); l.htmlFor = b.id = id; b.type = 'range'; const list = q.values?.length; [b.min, b.max, b.step] = list ? [0, q.values.length - 1, 1] : [q.min, q.max, q.step]; b.value = q.init;
        const show = () => { o.replaceChildren(...fillMath(el('span', '', list ? q.values[+b.value] : (+b.value).toFixed(q.digits ?? 1).replace('-', '−'))).childNodes) }; show(); b.oninput = () => { this.v[q.id] = +b.value; show(); this.soon() }; w.append(l, b, o);
        if (q.play) { const p = el('button', '', 'Play'); p.type = 'button'; let run = 0; const stop = () => { run = 0; p.textContent = 'Play' };
          const go = (t0, v0, id) => t => { if (run !== id || this.state != 'open') return stop(); const x = Math.min(q.max, v0 + (t - t0) / 1000 / q.play * (q.max - q.min)); b.value = x; this.v[q.id] = +b.value; show(); this.soon(); x >= q.max ? stop() : requestAnimationFrame(go(t0, v0, id)) };
          p.onclick = () => { if (run) return stop(); const v0 = +b.value >= q.max ? q.min : +b.value, id = run = Math.random() + 1; p.textContent = 'Pause'; const t = performance.now(); go(t, v0, id)(t) }; b.addEventListener('pointerdown', stop); w.append(p) } }
      if (q.only) w.dataset.only = JSON.stringify(q.only); c.append(w) }
    const t = el('div', 'c tools'); for (const [n, f] of [['Reset view', () => this.view()], ['Zoom in', () => this.zoom(.8)], ['Zoom out', () => this.zoom(1.25)], ['Enlarge', x => this.big(x.currentTarget)]]) { const b = el('button', '', n); b.type = 'button'; b.onclick = f; t.append(b) } c.append(t);
    for (const w of this.views) this.hand(w.c); new ResizeObserver(() => this.resized()).observe(this.stage) }
  /* turning with mouse, finger or arrow keys; two fingers zoom, the right button or Shift moves */
  hand(c) {
    c.tabIndex = 0; c.setAttribute('role', 'img'); c.setAttribute('aria-label', '3D model. Arrow keys turn it, plus and minus change its size.'); const P = new Map(); let gap = 0;
    c.addEventListener('contextmenu', e => e.preventDefault()); c.addEventListener('pointerdown', e => { P.set(e.pointerId, [e.clientX, e.clientY]); c.setPointerCapture(e.pointerId); gap = 0 });
    c.addEventListener('pointermove', e => { const p = P.get(e.pointerId); if (!p) return; const dx = e.clientX - p[0], dy = e.clientY - p[1]; P.set(e.pointerId, [e.clientX, e.clientY]);
      if (P.size > 1) { const [a, b] = [...P.values()], d = Math.hypot(a[0] - b[0], a[1] - b[1]); if (gap) this.zoom(gap / d); gap = d } else if (e.buttons & 2 || e.shiftKey) this.move(dx / c.clientHeight, dy / c.clientHeight); else this.turn(-dx * .009, dy * .009) });
    for (const n of ['pointerup', 'pointercancel']) c.addEventListener(n, e => { P.delete(e.pointerId); gap = 0 });
    c.addEventListener('keydown', e => { const k = {ArrowLeft: [.12, 0], ArrowRight: [-.12, 0], ArrowUp: [0, .12], ArrowDown: [0, -.12]}[e.key]; if (k) this.turn(...k); else if (e.key == '+' || e.key == '=') this.zoom(.8); else if (e.key == '-') this.zoom(1.25); else return; e.preventDefault() }) }
  arm() { const {eye: e, center: c} = this.cam; return [e.x - c.x, e.y - c.y, e.z - c.z] }
  aim(b, m = this.cam.center) { this.cam = {eye: {x: m.x + b[0], y: m.y + b[1], z: m.z + b[2]}, center: m}; this.touched = true; this.repaint() }
  turn(a, h) { if (!this.cam) return; const b = this.arm(), r = Math.hypot(...b), p = Math.atan2(b[1], b[0]) + a, q = Math.max(-1.55, Math.min(1.55, Math.asin(b[2] / r) + h)); this.aim([r * Math.cos(q) * Math.cos(p), r * Math.cos(q) * Math.sin(p), r * Math.sin(q)]) }
  zoom(k) { if (this.cam) this.aim(this.arm().map(x => x * k)) }
  move(x, y) { if (!this.cam) return; const b = this.arm(), d = 2 * Math.hypot(...b) * Math.tan(Math.PI / 8), r = unit(cross([0, 0, 1], b)), u = unit(cross(b, r)), c = this.cam.center, m = [c.x, c.y, c.z].map((v, i) => v + d * (y * u[i] - x * r[i])); this.aim(b, {x: m[0], y: m[1], z: m[2]}) }
  soon() { if (!this.q) this.q = requestAnimationFrame(() => { this.q = 0; this.draw() }) }
  repaint() { if (!this.r) this.r = requestAnimationFrame(() => { this.r = 0; this.paint() }) }
  frame() {
    const s = this.s; if (!this.pre) return s.frame(this.v); let i = 0, C = s.controls, o = s; if (s.parts) { o = s.part[this.v[C[0].id]]; C = C.slice(1) }
    for (const c of C) if (!c.target) i = i * (c.kind == 'check' ? 2 : c.values.length) + this.v[c.id]; const f = unpack(o, o.frames[i]);
    for (const c of C) if (c.target) for (const t of f.traces) if (t.meta == c.target) { if (c.prop == 'colour') t.surfacecolor = f.colours[this.v[c.id]]; if (c.prop == 'hide') t.visible = !this.v[c.id] }
    return f }
  layout(f) {
    const s = this.s, k = s.refit ? JSON.stringify(this.v) : 'all'; this.bx ||= {};
    if (!this.bx[k]) { const p = (this.pre ? (s.refit ? [f] : s.frames.map(f => unpack(s, f))) : (s.sample ? s.sample.map(v => s.frame({...this.v, ...v})) : [f])).flatMap(points); this.bx[k] = {p, b: s.box || boxOf(p)} }
    return this.bx[k] }
  draw(refit) {
    if (this.state != 'open') return; if (this.s.parts) { const p = this.part(); if (p) return p.then(() => this.draw(refit), x => this.fail(x.message)) }
    const f = this.frame(), B = this.layout(f), P = f.panels || [f];
    for (const w of this.e.querySelectorAll('[data-only]')) w.hidden = Object.entries(JSON.parse(w.dataset.only)).some(([k, a]) => !a.includes(this.v[k]));
    const read = (e, num) => { const n = num || []; if (e.children.length == n.length && n.every(([k], i) => e.children[i].dataset.k == k)) n.forEach(([, x], i) => { const t = '= ' + x.replace(/-/g, '−'), v = e.children[i].lastChild; if (v.textContent != t) v.textContent = t }); else e.replaceChildren(...n.map(([k, x]) => { const e = el('span'); e.dataset.k = k; e.append(math(k), el('span', 'val', '= ' + x.replace(/-/g, '−'))); return e })) }; read(this.e.querySelector('.num'), f.num);
    this.views.forEach((w, i) => { const L = Object.values(P[i].labels), key = L.map(l => l.t).join(); if (w.key != key) { w.key = key; w.im = L.map(l => { const e = math(l.t); e.className = 'lb'; return {e} }); w.ov.replaceChildren(...w.im.map(q => q.e)); for (const q of w.im) { q.w = q.e.offsetWidth + 4; q.h = q.e.offsetHeight + 2 } } L.forEach((l, j) => w.im[j].l = l); if (w.num) read(w.num, P[i].num); w.gl.set(P[i].traces, B.b) });
    const bar = P[0].traces.find(t => t.bar && t.visible !== false); if (this.bar !== bar) { this.bar = bar; this.stage.querySelector('.bar')?.remove(); if (bar) { const b = el('div', 'bar'), y = v => 100 * (v - bar.cmin) / (bar.cmax - bar.cmin); b.style.background = `linear-gradient(to top,${bar.colorscale.map(([p, c]) => `${c} ${100 * p}%`)})`; for (const [v, t] of bar.bar) { const e = el('span', '', t); e.style.bottom = y(v) + '%'; b.append(e) } this.stage.append(b) } }
    if (refit || !this.cam) { this.touched = false; this.cam = fit(B.p, B.b, f.cam || this.s.cam || [1.1, -1.35, .6], this.views[0].c.clientWidth, this.views[0].c.clientHeight) }
    this.paint() }
  view() { this.draw(true) }
  big(b) { const on = this.e.classList.toggle('big'); document.documentElement.classList.toggle('lock', on); b.textContent = on ? 'Close' : 'Enlarge'; this.touched = false }
  resized() { if (this.state != 'open' || this.asleep) return; for (const w of this.views) for (const q of w.im) { q.w = q.e.offsetWidth + 4; q.h = q.e.offsetHeight + 2 } this.touched ? this.repaint() : this.draw(true) }
  paint() { if (this.state != 'open' || this.asleep) return; try { for (const w of this.views) { w.gl.draw(this.cam); if (w.gl.m) this.put(w) } } catch (x) { this.fail(x.message) } }
  put(w) {
    const im = w.im, [W, H] = w.gl.size; for (const q of im) { const a = w.gl.project(q.l.p); q.x = a[0] + q.l.d[0]; q.y = a[1] + q.l.d[1] }
    for (let n = 0; n < 300; n++) { let m = 0; for (let i = 0; i < im.length; i++) for (let j = 0; j < i; j++) { const a = im[i], b = im[j], dx = a.x - b.x, dy = a.y - b.y, ox = (a.w + b.w) / 2 + 3 - Math.abs(dx), oy = (a.h + b.h) / 2 + 3 - Math.abs(dy); if (ox > 0 && oy > 0) { m = 1; if (oy <= ox) { const s = (dy < 0 ? -1 : 1) * oy / 2; a.y += s; b.y -= s } else { const s = (dx < 0 ? -1 : 1) * ox / 2; a.x += s; b.x -= s } } }
      for (const q of im) { q.x = Math.max(q.w / 2, Math.min(W - q.w / 2, q.x)); q.y = Math.max(q.h / 2 + 2, Math.min(H - q.h / 2 - 2, q.y)) } if (!m) break }
    for (const q of im) { q.e.style.left = q.x + 'px'; q.e.style.top = q.y + 'px' } }
}
document.querySelectorAll('figure[data-scene]').forEach(e => { const f = new Fig(e); e.fig = f; figs.push(f) });
/* load and draw a model when it comes near the screen, and let it sleep when it is far away; the simulations start when they come near */
const near = new IntersectionObserver(a => a.forEach(x => { if (x.isIntersecting) x.target.fig.open() }), {rootMargin: '400px 0px'}), far = new IntersectionObserver(a => a.forEach(x => { if (!x.isIntersecting && !x.target.classList.contains('big')) x.target.fig.sleep() }), {rootMargin: '1500px 0px'});
figs.forEach(f => { near.observe(f.e); far.observe(f.e) }); addEventListener('admgl', () => figs.forEach(f => f.paint()));
const live = new IntersectionObserver(a => a.forEach(x => { if (x.isIntersecting) { x.target.src = x.target.dataset.src; live.unobserve(x.target) } }), {rootMargin: '250px 0px'}); document.querySelectorAll('.live iframe').forEach(f => live.observe(f));
addEventListener('keydown', e => { if (e.key == 'Escape') document.querySelector('figure.big')?.querySelector('.tools button:last-child').click() });
addEventListener('message', e => { for (const f of document.querySelectorAll('.live iframe')) if (f.contentWindow === e.source && e.data?.height > 0) f.style.height = Math.min(4000, e.data.height) + 'px' });
if (innerWidth < 1100) document.querySelector('.side details').open = false;
})();
