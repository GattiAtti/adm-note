/* The drawing engine of the 3D models (WebGL 2, no library).  One hidden WebGL canvas serves all models; each model shows its picture on a plain canvas and is drawn only when something has changed.
   ADMGL.view(canvas) -> {set(traces, box), draw(camera), project(point), release()}
   Traces:  {type: 'surface', x, y, z (rows of numbers, or one typed array with n = [rows, columns]), opacity, and color, or surfacecolor with colorscale, cmin, cmax}
   A surface with opacity from 0.7 to 1 hides lighter ones behind it, pixel by pixel; lines, points and solid bodies always shine through.
            {type: 'mesh3d', color, opacity, and x, y, z with faces i, j, k, or a: [[foot, vector, radius, length of head], ...], k: [[tip, height], ...] for arrows and light cones}
            {type: 'scatter3d', mode: 'lines' or 'markers', x, y, z (null or NaN ends a curve), line: {color, width, dash}, marker: {color, size, symbol}}
   Camera:  {eye, center} in units of the box: the middle of the box is the origin, and its mean side has length 1.  Up is z, and the opening angle is 45 degrees. */
window.ADMGL = (() => {
const VERT = 9, SEG = 11, F45 = 1 / Math.tan(Math.PI / 8), LW = .55, MS = 1.6;            // numbers per vertex and per line piece; screen pixels per unit of line width and marker size
let gl, cv, P, stamp = 0, lost = false;
const head = '#version 300 es\nprecision highp float;';
const SRC = {
  tri: [`layout(location=0) in vec3 p;layout(location=1) in vec3 n;layout(location=2) in vec3 c;uniform mat4 M;out vec3 q,m,s;void main(){q=p;m=n;s=c;gl_Position=M*vec4(p,1);}`,
    `in vec3 q,m,s;uniform vec3 E;uniform sampler2D C;uniform float R;out vec4 o;
void main(){vec4 k=texture(C,vec2((s.x*255.+.5)/256.,(s.y+.5)/R));vec3 v=normalize(E-q),n=dot(m,m)>0.?normalize(m):v,l=normalize(vec3(4.,-6.,9.));if(dot(n,v)<0.)n=-n;float d=max(dot(n,l),0.),h=pow(max(dot(n,normalize(l+v)),0.),12.);
vec3 b=s.z>.5?k.rgb*(.95+.1*d):k.rgb*(.52+.6*d)+.2*h;o=vec4(min(b,1.),k.a);}`],
  line: [`layout(location=0) in vec2 t;layout(location=1) in vec3 a;layout(location=2) in vec3 b;layout(location=3) in vec4 k;layout(location=4) in vec4 w;uniform mat4 M;uniform vec2 S;out vec2 u;flat out vec4 c;flat out vec4 g;
void main(){vec4 A=M*vec4(a,1),B=M*vec4(b,1);if(A.w<.02||B.w<.02){gl_Position=vec4(2,2,2,1);return;}vec3 i=A.xyz/A.w,j=B.xyz/B.w;vec2 d=(j.xy-i.xy)*S*.5;float l=length(d),r=w.x*.5;d=l>1e-4?d/l:vec2(1,0);float e=r+1.;
u=vec2(mix(-e,l+e,t.x),t.y*e);vec2 x=i.xy*S*.5+d*u.x+vec2(-d.y,d.x)*u.y;gl_Position=vec4(x/S*2.,mix(i.z,j.z,l>1e-4?clamp(u.x/l,0.,1.):0.)-.0015,1);c=k;g=vec4(l,r,w.y,w.z);}`,
    `in vec2 u;flat in vec4 c;flat in vec4 g;uniform float R;out vec4 o;void main(){float x=clamp(u.x,0.,g.x),a=clamp((g.y-distance(u,vec2(x,0)))*R+.5,0.,1.);if(g.w>0.&&fract(mix(g.z,g.w,g.x>0.?x/g.x:0.))>.55)a=0.;if(a<.02)discard;o=vec4(c.rgb,a);}`],
  dot: [`layout(location=0) in vec2 t;layout(location=1) in vec3 a;layout(location=3) in vec4 k;layout(location=4) in vec4 w;uniform mat4 M;uniform vec2 S;out vec2 u;flat out vec4 c;flat out vec2 g;
void main(){vec4 A=M*vec4(a,1);if(A.w<.02){gl_Position=vec4(2,2,2,1);return;}float r=w.x*.5;u=vec2(t.x*2.-1.,t.y)*(r+1.);gl_Position=vec4(A.xy/A.w+u/S*2.,A.z/A.w-.002,1);c=k;g=vec2(r,w.y);}`,
    `in vec2 u;flat in vec4 c;flat in vec2 g;uniform float R;out vec4 o;void main(){float d=length(u),a=clamp((g.x-d)*R+.5,0.,1.);if(g.y>0.)a*=clamp((d-g.x*.6)*R+.5,0.,1.);if(a<.02)discard;o=vec4(c.rgb,a);}`]};
function init() {
  if (gl) return; cv = document.createElement('canvas'); gl = cv.getContext('webgl2', {alpha: false, antialias: true, powerPreference: 'low-power'}); if (!gl) throw new Error('this browser has WebGL 2 switched off');
  cv.addEventListener('webglcontextlost', e => { e.preventDefault(); lost = true }); cv.addEventListener('webglcontextrestored', () => { lost = false; stamp++; P = null; dispatchEvent(new Event('admgl')) }) }
function programs() {
  if (P) return; P = {}; for (const [n, [v, f]] of Object.entries(SRC)) { const p = gl.createProgram(); for (const [t, s] of [[gl.VERTEX_SHADER, v], [gl.FRAGMENT_SHADER, f]]) { const o = gl.createShader(t); gl.shaderSource(o, head + s); gl.compileShader(o); if (!gl.getShaderParameter(o, gl.COMPILE_STATUS) && !gl.isContextLost()) throw new Error(gl.getShaderInfoLog(o)); gl.attachShader(p, o) } gl.linkProgram(p); P[n] = {p, u: Object.fromEntries('MESCR'.split('').map(k => [k, gl.getUniformLocation(p, k)]))} }
  P.quad = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, P.quad); gl.bufferData(gl.ARRAY_BUFFER, new Float32Array([0, -1, 1, -1, 0, 1, 1, 1]), gl.STATIC_DRAW) }

/* ---- geometry ---- */
const TP = 2 * Math.PI, cross = (a, b) => [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]], rgb = h => [1, 3, 5].map(i => parseInt(h.slice(i, i + 2), 16));
/* arrows and light cones from their defining vectors -> {x, y, z, i, j, k} */
function solid(t) {
  if (t.x) { const f = t.f; return f ? {...t, i: f.map(q => q[0]), j: f.map(q => q[1]), k: f.map(q => q[2])} : t } const X = [], Y = [], Z = [], I = [], J = [], K = [], put = (x, y, z) => { X.push(x); Y.push(y); Z.push(z) }, face = (a, b, c) => { I.push(a); J.push(b); K.push(c) }, m = 14;
  for (const [px, py, pz, dx, dy, dz, r, h] of t.a || []) {
    const o = X.length, l = Math.hypot(dx, dy, dz), e = [dx / l, dy / l, dz / l]; let u = cross(e, Math.abs(e[0]) < .8 ? [1, 0, 0] : [0, 1, 0]); const n = Math.hypot(...u); u = u.map(a => a / n); const w = cross(e, u);
    for (const [s, q] of [[0, r], [l - h, r], [l - h, 2.7 * r]]) for (let i = 0; i < m; i++) { const c = q * Math.cos(TP * i / m), d = q * Math.sin(TP * i / m); put(px + s * e[0] + c * u[0] + d * w[0], py + s * e[1] + c * u[1] + d * w[1], pz + s * e[2] + c * u[2] + d * w[2]) } put(px + dx, py + dy, pz + dz);
    for (let i = 0; i < m; i++) { const j = (i + 1) % m; for (const k of [o, o + m]) { face(k + i, k + j, k + m + i); face(k + j, k + m + j, k + m + i) } face(o + 2 * m + i, o + 2 * m + j, o + 3 * m) } }
  for (const [x, y, z, h] of t.k || []) { const o = X.length, c = 48; put(x, y, z); for (let i = 0; i < c; i++) put(x + h * Math.cos(TP * i / c), y + h * Math.sin(TP * i / c), z + h); for (let i = 0; i < c; i++) face(o, o + i + 1, o + (i + 1) % c + 1) }
  return {...t, x: X, y: Y, z: Z, i: I, j: J, k: K} }
function build(traces, box) {
  const mid = box.map(r => (r[0] + r[1]) / 2), g = Math.cbrt(box.reduce((m, r) => m * (r[1] - r[0]), 1)), A = [], L = [], D = [], rows = []; let nv = 0, ni = 0, nl = 0, nd = 0;
  for (let t of traces) {
    if (t.visible === false) continue;
    if (t.type == 'scatter3d') { t.mode == 'markers' ? (nd += t.x.length, D.push(t)) : (nl += t.x.length, L.push(t)); continue }
    if (t.type == 'mesh3d') t = solid(t); const nested = Array.isArray(t.x[0]), n = t.type == 'surface' ? nested ? [t.x.length, t.x[0].length] : t.n : null, v = n ? n[0] * n[1] : t.x.length, f = n ? 2 * (n[0] - 1) * (n[1] - 1) : t.i.length;
    A.push({t, n, nested, v, f, flat: !!t.flatshading}); nv += t.flatshading ? 3 * f : v; ni += f }
  const V = new Float32Array(nv * VERT), op = [], hi = [], lo = [], raise = []; let o = 0, rad = 0;            // opaque, nearly opaque and light triangles
  for (const {t, n, nested, v, f, flat} of A) {
    const get = a => nested ? a.flat() : a, x = get(t.x), y = get(t.y), z = get(t.z), c = t.surfacecolor && !t.flat ? Array.isArray(t.surfacecolor[0]) ? t.surfacecolor.flat() : t.surfacecolor : null, a = t.opacity ?? 1, row = rows.length, clear = a == 1 ? op : a < .7 ? lo : hi, base = o;
    raise.push(t.swell || 1); rows.push([c ? t.colorscale : [[0, t.color || t.colorscale[0][1]], [1, t.color || t.colorscale[0][1]]], a]);
    const put = i => { const q = o++ * VERT; V[q] = (x[i] - mid[0]) / g; V[q + 1] = (y[i] - mid[1]) / g; V[q + 2] = (z[i] - mid[2]) / g; V[q + 6] = c ? Math.min(1, Math.max(0, (c[i] - t.cmin) / (t.cmax - t.cmin))) : 0; V[q + 7] = row; V[q + 8] = t.matt ? 1 : 0; const r = V[q] ** 2 + V[q + 1] ** 2 + V[q + 2] ** 2; if (r > rad) rad = r; return o - 1 };
    const tri = (a, b, c) => { const i = a * VERT, j = b * VERT, k = c * VERT, ux = V[j] - V[i], uy = V[j + 1] - V[i + 1], uz = V[j + 2] - V[i + 2], wx = V[k] - V[i], wy = V[k + 1] - V[i + 1], wz = V[k + 2] - V[i + 2], nx = uy * wz - uz * wy, ny = uz * wx - ux * wz, nz = ux * wy - uy * wx; if (!(nx * nx + ny * ny + nz * nz > 1e-20)) return; for (const p of [i, j, k]) { V[p + 3] += nx; V[p + 4] += ny; V[p + 5] += nz } clear.push(a, b, c) };
    if (flat) for (let i = 0; i < f; i++) tri(put(t.i[i]), put(t.j[i]), put(t.k[i]));
    else { for (let i = 0; i < v; i++) put(i); if (n) { const m = n[1]; for (let i = 0; i < n[0] - 1; i++) for (let j = 0; j < m - 1; j++) { const p = base + i * m + j; tri(p, p + m, p + 1); tri(p + 1, p + m, p + m + 1) } } else for (let i = 0; i < f; i++) tri(base + t.i[i], base + t.j[i], base + t.k[i]) } }
  /* colours: one row of 256 values for each surface */
  const C = new Uint8Array(rows.length * 1024); rows.forEach(([s, a], r) => { const S = s.map(([p, h]) => [p, rgb(h)]); let k = 0; for (let i = 0; i < 256; i++) { const u = i / 255; while (k < S.length - 2 && u > S[k + 1][0]) k++; const [p, c] = S[k], [q, d] = S[k + 1], w = (u - p) / (q - p || 1), e = 4 * (256 * r + i); for (let j = 0; j < 3; j++) C[e + j] = Math.round(c[j] + (d[j] - c[j]) * w); C[e + 3] = Math.round(255 * a) } });
  const seg = new Float32Array(nl * SEG), dt = new Float32Array(nd * SEG), U = new Uint8Array(seg.buffer), W = new Uint8Array(dt.buffer); let s = 0, d = 0;
  for (const t of L) { const {x, y, z} = t, n = x.length, c = rgb(t.line.color), w = Math.max(t.line.width * LW, 1), dash = !!t.line.dash; let arc = 0;
    for (let i = 0; i + 1 < n; i++) { if (x[i] == null || x[i + 1] == null || x[i] !== x[i] || x[i + 1] !== x[i + 1]) { arc = 0; continue }
      const q = s++ * SEG; seg[q] = (x[i] - mid[0]) / g; seg[q + 1] = (y[i] - mid[1]) / g; seg[q + 2] = (z[i] - mid[2]) / g; seg[q + 3] = (x[i + 1] - mid[0]) / g; seg[q + 4] = (y[i + 1] - mid[1]) / g; seg[q + 5] = (z[i + 1] - mid[2]) / g; U.set(c, 4 * (q + 6)); seg[q + 7] = w;
      rad = Math.max(rad, seg[q] ** 2 + seg[q + 1] ** 2 + seg[q + 2] ** 2, seg[q + 3] ** 2 + seg[q + 4] ** 2 + seg[q + 5] ** 2); if (dash) { seg[q + 8] = arc; arc += Math.hypot(seg[q + 3] - seg[q], seg[q + 4] - seg[q + 1], seg[q + 5] - seg[q + 2]) / .028; seg[q + 9] = arc } } }
  for (const t of D) { const c = rgb(t.marker.color); for (let i = 0; i < t.x.length; i++) { const q = d++ * SEG; dt[q] = (t.x[i] - mid[0]) / g; dt[q + 1] = (t.y[i] - mid[1]) / g; dt[q + 2] = (t.z[i] - mid[2]) / g; W.set(c, 4 * (q + 6)); dt[q + 7] = t.marker.size * MS; dt[q + 8] = t.marker.symbol == 'circle-open' ? 1 : 0; rad = Math.max(rad, dt[q] ** 2 + dt[q + 1] ** 2 + dt[q + 2] ** 2) } }
  /* centres of the transparent triangles, by which they are ordered from back to front; swell > 1 puts a strip that lies on a round wall outside it */
  const tr = hi.concat(lo), nh = hi.length / 3, nt = tr.length / 3, Q = new Float32Array(3 * nt); for (let i = 0; i < nt; i++) for (let k = 0; k < 3; k++) Q[3 * i + k] = (V[tr[3 * i] * VERT + k] + V[tr[3 * i + 1] * VERT + k] + V[tr[3 * i + 2] * VERT + k]) / 3 * (k < 2 ? raise[V[tr[3 * i] * VERT + 7]] : 1);
  return {mid, g, V, C, rows: rows.length, nh, op: new Uint32Array(op), tr: new Uint32Array(tr), out: new Uint32Array(tr.length), Q, key: new Uint16Array(nt), seg: seg.subarray(0, s * SEG), dt, s, d, rad: Math.sqrt(rad) + .02} }
const count = new Uint32Array(65537);
function order(G, e) {                                                   // counting sort by distance; the nearly opaque triangles come first
  const n = G.key.length, {Q, key, tr, out} = G; if (!n) return; let a = 1e9, b = -1e9; const d = order.d?.length >= n ? order.d : order.d = new Float32Array(n); for (let i = 0; i < n; i++) { const v = d[i] = Math.hypot(Q[3 * i] - e[0], Q[3 * i + 1] - e[1], Q[3 * i + 2] - e[2]); if (v < a) a = v; if (v > b) b = v }
  const s = 32767 / (b - a || 1); count.fill(0); for (let i = 0; i < n; i++) { const k = ((b - d[i]) * s | 0) + (i < G.nh ? 0 : 32768); key[i] = k; count[k + 1]++ } for (let i = 0; i < 65536; i++) count[i + 1] += count[i]; for (let i = 0; i < n; i++) { const p = 3 * count[key[i]]++; out[p] = tr[3 * i]; out[p + 1] = tr[3 * i + 1]; out[p + 2] = tr[3 * i + 2] } }
function matrix(cam, asp, rad) {
  const e = [cam.eye.x, cam.eye.y, cam.eye.z], c = [cam.center.x, cam.center.y, cam.center.z], b = e.map((v, i) => v - c[i]), n = Math.hypot(...b); b.forEach((v, i) => b[i] = v / n); const r = cross([0, 0, 1], b), m = Math.hypot(...r); r.forEach((v, i) => r[i] = v / m); const u = cross(b, r), dot = (p, q) => p[0] * q[0] + p[1] * q[1] + p[2] * q[2];
  const D = Math.hypot(...e), far = D + rad, near = Math.max(.02, D - rad), A = F45 / asp, z1 = -(far + near) / (far - near), z2 = -2 * far * near / (far - near), t = -dot(b, e);              // depth along -b is w
  return {e, M: new Float32Array([A * r[0], F45 * u[0], z1 * b[0], -b[0], A * r[1], F45 * u[1], z1 * b[1], -b[1], A * r[2], F45 * u[2], z1 * b[2], -b[2], -A * dot(r, e), -F45 * dot(u, e), z1 * t + z2, -t])} }

class View {
  constructor(c) { this.c = c; this.x = c.getContext('2d') }
  set(traces, box) { init(); this.G = build(traces, box); this.fresh = false }
  upload() {
    const G = this.G, B = this.stamp == stamp && this.B || (this.B = {}); this.stamp = stamp; const buf = (k, t, d, u) => { B[k] ||= gl.createBuffer(); gl.bindBuffer(t, B[k]); gl.bufferData(t, d, u || gl.STATIC_DRAW) }, vao = (k, f) => { if (B[k]) return; B[k] = gl.createVertexArray(); gl.bindVertexArray(B[k]); f(); gl.bindVertexArray(null) }, at = (l, n, s, o, d = 0, T = gl.FLOAT, N = false) => { gl.enableVertexAttribArray(l); gl.vertexAttribPointer(l, n, T, N, s, o); gl.vertexAttribDivisor(l, d) };
    gl.bindVertexArray(null); buf('v', gl.ARRAY_BUFFER, G.V); buf('s', gl.ARRAY_BUFFER, G.seg); buf('d', gl.ARRAY_BUFFER, G.dt); buf('o', gl.ELEMENT_ARRAY_BUFFER, G.op); buf('t', gl.ELEMENT_ARRAY_BUFFER, G.out, gl.DYNAMIC_DRAW);
    vao('V', () => { gl.bindBuffer(gl.ARRAY_BUFFER, B.v); at(0, 3, 4 * VERT, 0); at(1, 3, 4 * VERT, 12); at(2, 3, 4 * VERT, 24) });
    for (const [k, b] of [['S', 's'], ['D', 'd']]) vao(k, () => { gl.bindBuffer(gl.ARRAY_BUFFER, P.quad); at(0, 2, 0, 0); gl.bindBuffer(gl.ARRAY_BUFFER, B[b]); at(1, 3, 4 * SEG, 0, 1); at(2, 3, 4 * SEG, 12, 1); at(3, 4, 4 * SEG, 24, 1, gl.UNSIGNED_BYTE, true); at(4, 3, 4 * SEG, 28, 1) });
    B.c ||= gl.createTexture(); gl.bindTexture(gl.TEXTURE_2D, B.c); gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA8, 256, Math.max(1, G.rows), 0, gl.RGBA, gl.UNSIGNED_BYTE, G.rows ? G.C : new Uint8Array(1024)); for (const [a, b] of [[gl.TEXTURE_MIN_FILTER, gl.LINEAR], [gl.TEXTURE_MAG_FILTER, gl.LINEAR], [gl.TEXTURE_WRAP_S, gl.CLAMP_TO_EDGE], [gl.TEXTURE_WRAP_T, gl.CLAMP_TO_EDGE]]) gl.texParameteri(gl.TEXTURE_2D, a, b);
    this.fresh = true }
  draw(cam) {
    const G = this.G; if (!G) return; const w0 = this.c.clientWidth, h0 = this.c.clientHeight; if (!w0 || !h0) return; const dpr = Math.min(devicePixelRatio || 1, 2), w = Math.round(w0 * dpr), h = Math.round(h0 * dpr); this.size = [w0, h0]; const {M, e} = this.m = matrix(cam, w / h, G.rad);
    if (lost || gl.isContextLost()) return; programs(); if (!this.fresh || this.stamp != stamp) this.upload(); if (cv.width < w || cv.height < h) { cv.width = Math.max(cv.width, w); cv.height = Math.max(cv.height, h) }
    const B = this.B, S = [w / dpr, h / dpr], use = p => { gl.useProgram(p.p); gl.uniformMatrix4fv(p.u.M, false, M); gl.uniform2f(p.u.S, ...S); return p.u }; gl.viewport(0, 0, w, h); gl.enable(gl.SCISSOR_TEST); gl.scissor(0, 0, w, h); gl.clearColor(1, 1, 1, 1); gl.depthMask(true); gl.clear(gl.COLOR_BUFFER_BIT | gl.DEPTH_BUFFER_BIT); gl.enable(gl.DEPTH_TEST); gl.depthFunc(gl.LEQUAL); gl.disable(gl.BLEND);
    let u = use(P.tri); gl.uniform3fv(u.E, e); gl.uniform1i(u.C, 0); gl.uniform1f(u.R, Math.max(1, G.rows)); gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, B.c); gl.bindVertexArray(B.V); if (G.op.length) { gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, B.o); gl.drawElements(gl.TRIANGLES, G.op.length, gl.UNSIGNED_INT, 0) }
    gl.enable(gl.SAMPLE_ALPHA_TO_COVERAGE); if (G.s) { gl.uniform1f(use(P.line).R, dpr); gl.bindVertexArray(B.S); gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, 4, G.s) } if (G.d) { gl.uniform1f(use(P.dot).R, dpr); gl.bindVertexArray(B.D); gl.drawArraysInstanced(gl.TRIANGLE_STRIP, 0, 4, G.d) } gl.disable(gl.SAMPLE_ALPHA_TO_COVERAGE);
    if (G.tr.length) { order(G, e); gl.useProgram(P.tri.p); gl.bindVertexArray(B.V); gl.bindBuffer(gl.ELEMENT_ARRAY_BUFFER, B.t); gl.bufferSubData(gl.ELEMENT_ARRAY_BUFFER, 0, G.out); gl.enable(gl.BLEND); gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA); const n = 3 * G.nh; if (n) gl.drawElements(gl.TRIANGLES, n, gl.UNSIGNED_INT, 0); gl.depthMask(false); if (G.tr.length > n) gl.drawElements(gl.TRIANGLES, G.tr.length - n, gl.UNSIGNED_INT, 4 * n); gl.depthMask(true) }
    gl.bindVertexArray(null); if (this.c.width != w || this.c.height != h) { this.c.width = w; this.c.height = h } this.x.drawImage(cv, 0, cv.height - h, w, h, 0, 0, w, h) }
  project(p) { const {mid, g} = this.G, M = this.m.M, a = p.map((v, k) => (v - mid[k]) / g), q = [0, 1, 3].map(i => M[i] * a[0] + M[4 + i] * a[1] + M[8 + i] * a[2] + M[12 + i]); return [this.size[0] * (1 + q[0] / q[2]) / 2, this.size[1] * (1 - q[1] / q[2]) / 2] }
  release() { if (this.B && this.stamp == stamp && gl) for (const [k, b] of Object.entries(this.B)) 'VSD'.includes(k) ? gl.deleteVertexArray(b) : k == 'c' ? gl.deleteTexture(b) : gl.deleteBuffer(b); this.B = null; this.fresh = false }
}
return {view: c => new View(c), solid} })();
