/* Runtime of the figures.  A scene file calls SCENE(name, formulas, scene).
   scene = {controls, cam, frames}         frames computed beforehand, or
           {controls, cam, box, frame(v)}  frame computed here from the control values v.
   A frame is {traces, labels: {k: {p:[x,y,z], t:formula, d:[dx,dy]}}, num: [[formula, text], ...]}.
   A scene with panels: [title, ...] shows several diagrams side by side; its frame is {panels: [frame, ...], num}, and all diagrams share the controls and the camera. */
(() => {
const S = {}, wait = {}, F = {}, figs = [];
const LI = {ambient: .55, diffuse: .75, specular: .25, roughness: .45, fresnel: .15}, LP = {x: 4000, y: -6000, z: 9000};
const el = (t, c, h) => { const e = document.createElement(t); if (c) e.className = c; if (h != null) e.innerHTML = h; return e };
window.SCENE = (n, tex, s) => { Object.assign(F, tex); S[n] = s; wait[n]?.() };
const script = src => new Promise((ok, no) => { const e = el('script'); e.src = src; e.onload = ok; e.onerror = () => no(new Error('cannot load ' + src)); document.head.append(e) });
let plotly; const needPlotly = () => plotly ||= script('assets/plotly.min.js');
const need = n => S[n] ? Promise.resolve() : (wait['p' + n] ||= new Promise((ok, no) => { wait[n] = ok; script('scenes/' + n + '.js').catch(no) }));
function math(k) { const [vb, w, h, d, inner, alt] = F[k], s = el('span', 'mm', `<svg class="m" role="img" viewBox="${vb}" style="width:${w}em;height:${h + d}em;vertical-align:${-d}em">${inner}</svg>`); s.firstChild.setAttribute('aria-label', alt); return s }
const fillMath = e => { e.querySelectorAll('i[data-m]').forEach(i => i.replaceWith(math(i.dataset.m))); return e };

/* ---- linear algebra for the camera and the labels ---- */
const mul = (m, w) => [0, 1, 2, 3].map(i => m[i] * w[0] + m[4 + i] * w[1] + m[8 + i] * w[2] + m[12 + i] * w[3]);
const dot = (a, b) => a[0] * b[0] + a[1] * b[1] + a[2] * b[2], cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]], unit = a => a.map(x => x / Math.hypot(...a));
const flat = a => Array.isArray(a[0]) ? a.flat() : a;
function points(fr) { const r = []; for (const t of fr.panels ? fr.panels.flatMap(p => p.traces) : fr.traces) { const x = flat(t.x), y = flat(t.y), z = flat(t.z), k = Math.max(1, x.length / 150 | 0); for (let i = 0; i < x.length; i += k) if (x[i] != null) r.push([x[i], y[i], z[i]]) } return r }
function boxOf(p) { const b = [[1e9, -1e9], [1e9, -1e9], [1e9, -1e9]]; for (const q of p) for (let k = 0; k < 3; k++) { b[k][0] = Math.min(b[k][0], q[k]); b[k][1] = Math.max(b[k][1], q[k]) } return b.map(([l, m]) => [l - .03, m + .03]) }
/* smallest distance along the chosen direction at which every point lies in the pane */
function fit(pts, box, dir, w, h) {
  const f = 1 / Math.tan(Math.PI / 8), A = [f * h / w, f], g = Math.cbrt(box.reduce((m, r) => m * (r[1] - r[0]), 1)), b = unit(dir), r = unit(cross([0, 0, 1], b)), u = cross(b, r);
  const q = pts.map(a => { const z = a.map((x, k) => (x - (box[k][0] + box[k][1]) / 2) / g); return [dot(r, z), dot(u, z), dot(b, z)] });
  const span = (k, D) => { let l = -1e9, m = 1e9; for (const a of q) { const t = (D - a[2]) * .9 / A[k]; l = Math.max(l, a[k] - t); m = Math.min(m, a[k] + t) } return [l, m] };
  let lo = 0, hi = 30; for (let n = 0; n < 45; n++) { const D = (lo + hi) / 2, ok = q.every(a => D - a[2] > .05) && [0, 1].every(k => { const [l, m] = span(k, D); return l <= m }); ok ? hi = D : lo = D }
  const x = span(0, hi), y = span(1, hi), c = [0, 1, 2].map(k => r[k] * (x[0] + x[1]) / 2 + u[k] * (y[0] + y[1]) / 2), e = c.map((v, k) => v + b[k] * hi), O = a => ({x: a[0], y: a[1], z: a[2]}); return {eye: O(e), center: O(c)} }

class Fig {
  constructor(e) { this.e = e; this.name = e.dataset.scene; this.stage = e.querySelector('.stage'); this.views = [{gd: e.querySelector('.plot'), ov: e.querySelector('.ov'), im: [], key: ''}]; this.act = 0; this.state = 'idle' }
  fresh() { this.views.forEach(w => w.key = '') }
  async open() {
    if (this.state != 'idle') return; this.state = 'loading';
    try { await Promise.all([needPlotly(), need(this.name)]) } catch (x) { this.fail(x.message); return }
    if (!this.s) this.build();
    this.e.querySelector('.wait')?.remove(); this.state = 'open';
    try { await this.draw(true) } catch (x) { this.fail(x.message) } }
  fail(m) { this.state = 'failed'; const w = this.e.querySelector('.wait') || this.stage.appendChild(el('p', 'wait')); w.textContent = 'This model could not be shown: ' + m }
  close() { if (this.state != 'open') return; for (const w of this.views) { Plotly.purge(w.gd); w.ov.replaceChildren(); w.im = []; w.key = '' } this.state = 'idle' }
  build() {
    const s = this.s = S[this.name], c = this.e.querySelector('.ctl'); this.v = {}; this.pre = !s.frame;
    if (s.panels) { this.stage.classList.add('multi'); this.stage.replaceChildren(); this.views = s.panels.map((t, i) => { const c = el('div', 'cell'), a = el('div', 'pane'), w = {gd: el('div', 'plot'), ov: el('div', 'ov'), num: el('div', 'pnum'), im: [], key: ''}; a.append(w.gd, w.ov); c.append(fillMath(el('p', 'ph', t)), a, w.num); c.addEventListener('pointerdown', () => this.act = i, true); this.stage.append(c); return w }) }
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
    this.stage.addEventListener('pointerdown', () => this.touched = true);
    /* no hover search in the models: it is not used, slows them down, and can fail while a model is being replaced */
    for (const n of ['mousemove', 'pointermove']) this.stage.addEventListener(n, x => { if (!x.buttons) x.stopPropagation() }, true); new ResizeObserver(() => this.resized()).observe(this.stage) }
  soon() { if (!this.q) this.q = requestAnimationFrame(() => { this.q = 0; this.draw() }) }
  frame() {
    const s = this.s; if (!this.pre) return s.frame(this.v);
    let i = 0; for (const c of s.controls) if (!c.target) i = i * (c.kind == 'check' ? 2 : c.values.length) + this.v[c.id]; const f = s.frames[i];
    for (const c of s.controls) if (c.target) for (const t of f.traces) if (t.meta == c.target) { if (c.prop == 'colour') t.surfacecolor = f.colours[this.v[c.id]]; if (c.prop == 'hide') t.visible = !this.v[c.id] }
    return f }
  layout(f) {
    const s = this.s, k = s.refit ? JSON.stringify(this.v) : 'all'; this.bx ||= {};
    if (!this.bx[k]) { const p = (this.pre ? (s.refit ? [f] : s.frames) : (s.sample ? s.sample.map(v => s.frame({...this.v, ...v})) : [f])).flatMap(points); this.bx[k] = {p, b: s.box || boxOf(p)} }
    return this.bx[k] }
  draw(refit) {
    if (this.state != 'open') return; const f = this.frame(), B = this.layout(f), ax = r => ({visible: false, showspikes: false, range: r});
    for (const w of this.e.querySelectorAll('[data-only]')) w.hidden = Object.entries(JSON.parse(w.dataset.only)).some(([k, a]) => !a.includes(this.v[k]));
    const dress = T => T.map(t => { const o = {hoverinfo: 'skip', showlegend: false, ...t}; if (t.type == 'surface' || t.type == 'mesh3d') { o.lighting ||= LI; o.lightposition ||= LP } if (t.type == 'surface') { o.showscale = !!t.showscale; o.contours = {x: {highlight: false}, y: {highlight: false}, z: {highlight: false}}; if (t.flat) { o.surfacecolor = t.z.map(r => r.map(() => 0)); delete o.flat } } return o });
    const read = (e, num) => e.replaceChildren(...(num || []).map(([k, x]) => { const e = el('span'); e.append(math(k), el('span', 'val', '= ' + x.replace(/-/g, '−'))); return e })), P = f.panels || [f]; read(this.e.querySelector('.num'), f.num);
    this.views.forEach((w, i) => { w.ov.replaceChildren(); w.im = Object.values(P[i].labels).map(l => { const e = math(l.t); e.className = 'lb'; w.ov.append(e); return {l, e, w: e.offsetWidth + 4, h: e.offsetHeight + 2} }); w.key = ''; if (w.num) read(w.num, P[i].num) });
    if (refit || !this.cam) this.cam = this.camera(f, B); else if (f.panels) this.cam = this.scene()?.getCamera() || this.cam;
    this.rev = (this.rev || 0) + (refit ? 1 : 0);
    return Promise.all(this.views.map((w, i) => Plotly.react(w.gd, dress(P[i].traces), {margin: {l: 0, r: 0, t: 0, b: 0}, paper_bgcolor: 'rgba(0,0,0,0)', showlegend: false, uirevision: this.rev, scene: {xaxis: ax(B.b[0]), yaxis: ax(B.b[1]), zaxis: ax(B.b[2]), aspectmode: 'data', dragmode: 'turntable', camera: {...this.cam, up: {x: 0, y: 0, z: 1}}, uirevision: this.rev}}, {displayModeBar: false, scrollZoom: false, responsive: false}))) }
  camera(f, B) { return fit(B.p, B.b, f.cam || this.s.cam || [1.1, -1.35, .6], this.views[0].gd.clientWidth, this.views[0].gd.clientHeight) }
  scene(i = this.act) { return this.views[i].gd._fullLayout?.scene?._scene }
  view() { this.touched = false; this.draw(true) }
  zoom(k) { const g = this.scene(); if (!g) return; this.touched = true; const c = g.getCamera(), e = c.eye, m = c.center; for (const w of this.views) Plotly.relayout(w.gd, {'scene.camera': {...c, eye: {x: m.x + (e.x - m.x) * k, y: m.y + (e.y - m.y) * k, z: m.z + (e.z - m.z) * k}}}) }
  big(b) { const on = this.e.classList.toggle('big'); document.documentElement.classList.toggle('lock', on); b.textContent = on ? 'Close' : 'Enlarge'; this.touched = false }
  resized() { if (this.state != 'open' || !this.views.every(w => w.gd._fullLayout)) return; Promise.all(this.views.map(w => Plotly.Plots.resize(w.gd))).then(() => { this.fresh(); if (!this.touched) this.draw(true) }) }
  /* turning one diagram of a group turns the others */
  link() { const g = this.scene(); if (this.views.length < 2 || !g?.glplot) return; const c = g.getCamera(), k = JSON.stringify(c); if (k == this.ck) return; this.ck = k; this.views.forEach((w, i) => { const o = this.scene(i); if (i != this.act && o?.glplot) { o.setViewport({camera: c, aspectratio: o.fullSceneLayout.aspectratio}); o.glplot.redraw() } }) }
  place() { this.link(); this.views.forEach((w, i) => this.put(w, this.scene(i))) }
  put(w, g) {
    if (!g || !g.glplot) return;
    for (const o of g.glplot.objects) if (!o._np) { o.pick = () => null; o._np = 1 }
    const c = g.glplot.cameraParams, ds = g.dataScale, o = w.ov.getBoundingClientRect(), b = g.glplot.canvas.getBoundingClientRect(), W = b.width, H = b.height, X = b.left - o.left, Y = b.top - o.top, key = [...c.model, ...c.view, ...c.projection, W, H].join(); if (key == w.key) return; w.key = key; const im = w.im;
    for (const q of im) { const {p, d} = q.l, w = mul(c.projection, mul(c.view, mul(c.model, [p[0] * ds[0], p[1] * ds[1], p[2] * ds[2], 1]))); q.x = X + W * (1 + w[0] / w[3]) / 2 + d[0]; q.y = Y + H * (1 - w[1] / w[3]) / 2 + d[1] }
    for (let n = 0; n < 300; n++) { let m = 0; for (let i = 0; i < im.length; i++) for (let j = 0; j < i; j++) { const a = im[i], b = im[j], dx = a.x - b.x, dy = a.y - b.y, ox = (a.w + b.w) / 2 + 3 - Math.abs(dx), oy = (a.h + b.h) / 2 + 3 - Math.abs(dy); if (ox > 0 && oy > 0) { m = 1; if (oy <= ox) { const s = (dy < 0 ? -1 : 1) * oy / 2; a.y += s; b.y -= s } else { const s = (dx < 0 ? -1 : 1) * ox / 2; a.x += s; b.x -= s } } }
      for (const q of im) { q.x = Math.max(q.w / 2, Math.min(o.width - q.w / 2, q.x)); q.y = Math.max(q.h / 2 + 2, Math.min(o.height - q.h / 2 - 2, q.y)) } if (!m) break }
    for (const q of im) { q.e.style.left = q.x + 'px'; q.e.style.top = q.y + 'px' } }
}
document.querySelectorAll('figure[data-scene]').forEach(e => { const f = new Fig(e); e.fig = f; figs.push(f) });
/* open a model when it comes near the screen, close it when it is far away: browsers allow only a few WebGL views at once */
const near = new IntersectionObserver(a => a.forEach(x => { if (x.isIntersecting) x.target.fig.open() }), {rootMargin: '400px 0px'}), far = new IntersectionObserver(a => a.forEach(x => { if (!x.isIntersecting && !x.target.classList.contains('big')) x.target.fig.close() }), {rootMargin: (innerWidth < 700 ? 900 : 1800) + 'px 0px'});
figs.forEach(f => { near.observe(f.e); far.observe(f.e) });
(function tick() { for (const f of figs) if (f.state == 'open') f.place(); requestAnimationFrame(tick) })();
addEventListener('keydown', e => { if (e.key == 'Escape') document.querySelector('figure.big')?.querySelector('.tools button:last-child').click() });
addEventListener('message', e => { for (const f of document.querySelectorAll('.live iframe')) if (f.contentWindow === e.source && e.data?.height > 0) f.style.height = Math.min(4000, e.data.height) + 'px' });
if (innerWidth < 1100) document.querySelector('.side details').open = false;
})();
