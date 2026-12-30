/* Browser test of one chapter.  In the console of a chapter page:
     s = document.createElement('script'); s.src = 'src/test_page.js'; document.head.append(s)
   then  await testPage()  returns a list of problems (empty = fine) and what was tested. */
window.testPage = async () => {
  const bad = [], log = [], err = e => bad.push('script error: ' + (e.message || e.reason)); addEventListener('error', err); addEventListener('unhandledrejection', err);
  const nap = t => new Promise(r => setTimeout(r, t));
  for (const f of [...document.querySelectorAll('figure[data-scene]')].map(e => e.fig)) {
    f.e.scrollIntoView({block: 'center', behavior: 'instant'}); f.open(); for (let i = 0; i < 100 && f.state != 'open'; i++) await nap(50); if (f.state != 'open') { bad.push(f.name + ': ' + f.state); continue } await nap(60); let n = 0;
    const look = u => { n++; f.paint(); f.views.forEach((V, i) => one(V, f.views.length > 1 ? `[${i + 1}] ${u}` : u)) }, one = (V, w) => {
      const W = V.c.width, H = V.c.height; if (f.state != 'open' || W < 2) { bad.push(f.name + ' ' + w + ': no picture'); return }
      const p = V.c.getContext('2d').getImageData(0, 0, W, H).data; let c = 0, x0 = W, x1 = 0, y0 = H, y1 = 0;
      for (let y = 0; y < H; y += 3) for (let x = 0; x < W; x += 3) { const i = 4 * (y * W + x); if (p[i + 3] > 20 && p[i] + p[i + 1] + p[i + 2] < 735) { c++; x0 = Math.min(x0, x); x1 = Math.max(x1, x); y0 = Math.min(y0, y); y1 = Math.max(y1, y) } }
      const share = 9 * c / (W * H), span = Math.max((x1 - x0) / W, (y1 - y0) / H); if (share < .04) bad.push(`${f.name} ${w}: nearly empty (${(100 * share).toFixed(1)} %)`); if (span < (innerWidth > 700 ? .6 : .45) && !f.s.small) bad.push(`${f.name} ${w}: small in its frame (${span.toFixed(2)})`);
      const o = V.ov.getBoundingClientRect(), L = [...V.ov.children].map(e => e.getBoundingClientRect()); L.forEach((a, i) => { if (a.left < o.left - 1 || a.right > o.right + 1 || a.top < o.top - 1 || a.bottom > o.bottom + 1) bad.push(`${f.name} ${w}: label ${i} outside`); for (let j = 0; j < i; j++) { const b = L[j]; if (Math.min(a.right, b.right) - Math.max(a.left, b.left) > 2 && Math.min(a.bottom, b.bottom) - Math.max(a.top, b.top) > 2) bad.push(`${f.name} ${w}: labels ${j} and ${i} overlap`) } });
      if (/NaN|undefined|Infinity/.test([...f.e.querySelectorAll('.num, .pnum')].map(e => e.textContent).join())) bad.push(`${f.name} ${w}: bad number`) };
    look('start');
    for (const c of f.s.controls || []) { const was = f.v[c.id], vals = c.kind == 'check' ? [1] : c.values?.length ? c.values.map((_, i) => i) : [c.min, c.max];
      for (const v of vals) { f.v[c.id] = v; await f.draw(!!c.refit); await nap(30); look(c.id + '=' + v) } f.v[c.id] = was; await f.draw(!!c.refit) }
    log.push(`${f.name} ${n}`) }
  for (const e of document.querySelectorAll('figure')) if (!(e.querySelector('details.math')?.textContent.length > 200)) bad.push(e.id + ': no explanation of the mathematics'); document.querySelectorAll('details').forEach(d => d.open = true);
  if (innerWidth > 700) for (const e of document.querySelectorAll('.eqm')) if (e.scrollWidth > e.clientWidth + 1) bad.push('wide formula scrolls: ' + (e.closest('.eq').id || e.closest('figure')?.id || e.querySelector('svg')?.getAttribute('aria-label')) + ' ' + e.scrollWidth + '>' + e.clientWidth);
  if (document.documentElement.scrollWidth > innerWidth + 1) bad.push('page scrolls sideways'); const m = document.querySelectorAll('svg.m'); for (const s of m) if (!s.getAttribute('aria-label')) { bad.push('formula without a text'); break }
  return {bad, tested: log.join(', '), formulas: m.length, fonts: document.fonts.check('16px LM')} };
/* The same for the simulations of a page:  await testLive()  (about 25 s) */
window.testLive = async () => {
  const bad = [], out = [], nap = t => new Promise(r => setTimeout(r, t)), F = [...document.querySelectorAll('.live iframe')];
  for (const f of F) { f.scrollIntoView({block: 'center', behavior: 'instant'}); f.src ||= f.dataset.src; await nap(1500); f.contentWindow.addEventListener('error', e => bad.push(f.src + ': ' + e.message)) } await nap(18000);
  for (const f of F) {
    const d = f.contentDocument, W = f.contentWindow, n = f.src.split('/').pop(), t = d.getElementById('time'); f.scrollIntoView({block: 'center', behavior: 'instant'}); await nap(300);
    const shot = () => [...d.querySelectorAll('canvas')].map(c => { const k = document.createElement('canvas'); k.width = k.height = 80; const x = k.getContext('2d'); x.drawImage(c, 0, 0, 80, 80); const p = x.getImageData(0, 0, 80, 80).data, s = new Set(); let h = 0; for (let i = 0; i < p.length; i += 4) { s.add(p[i] >> 3 << 10 | p[i + 1] >> 3 << 5 | p[i + 2] >> 3); h = (h * 31 + p[i] + p[i + 1] * 3 + p[i + 2] * 7) | 0 } return {id: c.id, colours: s.size, h} });
    const at = async v => { t.value = +t.min + v * (t.max - t.min); t.dispatchEvent(new W.Event('input', {bubbles: true})); let s; await new Promise(r => W.requestAnimationFrame(() => { s = shot(); r() })); t.dispatchEvent(new W.Event('input', {bubbles: true})); const u = shot(); return s.map((a, i) => a.colours > u[i].colours ? a : u[i]) };
    const a = await at(.2), b = await at(.7); a.forEach((x, i) => { if (Math.max(x.colours, b[i].colours) < 3) bad.push(`${n} ${x.id}: blank`) }); if (a.every((x, i) => x.h == b[i].h)) bad.push(n + ': does not change with time');
    if (d.documentElement.scrollWidth > W.innerWidth + 1) bad.push(n + ': scrolls sideways'); if (Math.abs(parseFloat(f.style.height) - d.body.getBoundingClientRect().height) > 8) bad.push(n + ': frame height'); const num = [...d.querySelectorAll('dd')].map(x => x.textContent); if (/NaN|undefined/.test(num)) bad.push(n + ': bad number');
    out.push([n, W.innerWidth, f.style.height, a.map((x, i) => `${x.id} ${x.colours}/${b[i].colours}`).join(', '), num.join(' | ')]) }
  return {bad, out} };
