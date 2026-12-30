#!/usr/bin/env python3
"""Build the note: chapters/*.tex + scenes/ + live/ -> ../*.html, ../scenes, ../live, ../assets.

  python3 build.py            build everything (scenes only if their code changed)
  python3 build.py text       chapters only
All formulas are typeset by LaTeX and stored as SVG; nothing is loaded from the network."""
from datetime import datetime, timezone
import hashlib, html, json, os, re, shutil, subprocess, sys, tempfile
from pathlib import Path
SRC = Path(__file__).resolve().parent; OUT = SRC.parent; CACHE = SRC / '.cache'
sys.path.insert(0, str(SRC))
TITLE = 'Space-time as evolving space'; SUB = 'The ADM formalism in interactive pictures'
CHAPTERS = json.loads((SRC / 'chapters/order.json').read_text())        # [[id, short title], ...] in reading order
MACROS = (SRC / 'macros.tex').read_text(); SITE = json.loads((SRC / 'site.json').read_text())
ABOUT = 'An interactive note on the ADM formalism of general relativity, with three-dimensional models you can turn and simulations that run in the browser.'

# ---------------------------------------------------------------- formulas
class Tex:
    """Collects formulas, typesets the new ones in one LaTeX run, remembers them in .cache.  A formula places letter shapes ("glyphs"), and each shape is stored once per page or figure."""
    def __init__(s):
        CACHE.mkdir(exist_ok=True); s.f = CACHE / 'formulas.json'; s.db, s.gl = json.loads(s.f.read_text()) if s.f.exists() else ({}, {}); s.want = {}
    def key(s, t, display=False):
        t = t.strip(); full = (r'\displaystyle ' if display else '') + t
        k = 'm' + hashlib.sha1((MACROS + full).encode()).hexdigest()[:10]; s.want[k] = (full, t); return k
    def run(s):
        new = [k for k in s.want if k not in s.db]
        if not new: return
        with tempfile.TemporaryDirectory() as d:
            d = Path(d); body = '\n'.join(r'\begin{preview}$%s$\end{preview}' % s.want[k][0] for k in new)
            (d / 'l.tex').write_text(r'\documentclass[12pt]{article}\usepackage{amsmath,amssymb}\usepackage[dvips]{xcolor}\usepackage[active,dvips,tightpage]{preview}'
                                     '\n\\setlength\\PreviewBorder{0pt}\\setlength\\textwidth{2000pt}\n' + MACROS + '\n\\begin{document}\n' + body + '\n\\end{document}')
            if subprocess.run(['latex', '-interaction=batchmode', '-halt-on-error', 'l.tex'], cwd=d, stdout=subprocess.DEVNULL).returncode:
                sys.exit('LaTeX: ' + '\n'.join(re.findall(r'(?m)^!.*\n(?:.*\n){0,4}', (d / 'l.log').read_text(errors='replace'))))
            e = subprocess.run(['dvisvgm', '--no-fonts=0', '--exact', '--precision=3', '-p1-', '-o', 'l%p.svg', 'l.dvi'], cwd=d, check=True, capture_output=True, text=True).stderr
            dim = re.findall(r'width=([\d.]+)pt, height=([\d.]+)pt, depth=([\d.]+)pt', e); fs = sorted(d.glob('*.svg'), key=lambda f: int(f.stem[1:]))
            assert len(fs) == len(new) == len(dim), (len(fs), len(new), len(dim))
            for k, f, m in zip(new, fs, dim):
                x = f.read_text(); vb = re.search(r"viewBox='([^']+)'", x)[1]; inner = re.sub(r'<!--.*?-->', '', x[x.index('>', x.index('<svg')) + 1:x.rindex('</svg>')], flags=re.S)
                ids = {}
                for i, q in re.findall(r"<path id='([^']+)' d='([^']+)'/>", inner): ids[i] = 'g' + hashlib.sha1(q.encode()).hexdigest()[:8]; assert s.gl.setdefault(ids[i], q) == q
                inner = re.sub(r"<defs>.*?</defs>|<defs/>", '', inner, flags=re.S); inner = re.sub(r" xlink:href='#([^']+)'", lambda x: f" href='#{ids[x[1]]}'", inner); inner = re.sub(r" [xy]='0'", '', inner)
                inner = re.sub(r" id='page\d+'", '', inner); assert ' id=' not in inner and 'xlink' not in inner
                s.db[k] = [vb, *[round(float(q)/12, 4) for q in m], re.sub(r'\s*\n\s*', '', inner)]
        s.f.write_text(json.dumps([s.db, s.gl]))
    def alt(s, k): return re.sub(r'\\c[nstxey]\b\s*', '', s.want[k][1])
    def span(s, k):                                                       # inline use of a formula defined at the end of the page
        _, w, h, d, _ = s.db[k]
        return f'<svg class="m" role="img" aria-label="{html.escape(s.alt(k), True)}" style="width:{w}em;height:{h + d:.4g}em;vertical-align:{-d:.4g}em"><use href="#{k}"/></svg>'
    def defs(s, keys): return '<svg width="0" height="0" style="position:absolute" aria-hidden="true"><defs>' + ''.join(f'<path id="{g}" d="{q}"/>' for g, q in s.shapes(keys).items()) + '</defs>' + ''.join(f'<symbol id="{k}" viewBox="{s.db[k][0]}" preserveAspectRatio="xMidYMid meet">{s.db[k][4]}</symbol>' for k in keys) + '</svg>'
    def shapes(s, keys): return {g: s.gl[g] for g in dict.fromkeys(g for k in keys for g in re.findall(r"href='#(g\w+)'", s.db[k][4]))}
    def table(s, keys): return {k: [*s.db[k][:4], s.db[k][4], s.alt(k)] for k in keys}
TEX = Tex()

# ---------------------------------------------------------------- the LaTeX subset used in the chapters
def braces(t, i):                                                         # t[i] == '{' -> (content, index after '}')
    n = 0
    for j in range(i, len(t)):
        if t[j] == '\\': continue
        if t[j] == '{': n += 1
        if t[j] == '}':
            n -= 1
            if not n: return t[i + 1:j], j + 1
    raise SystemExit('unbalanced brace: ' + t[i:i + 80])
class Page:
    def __init__(s, cid, num, refs): s.id, s.num, s.refs, s.keys, s.neq, s.nfig, s.toc, s.title, s.scenes = cid, num, refs, [], 0, 0, [], '', []
    def m(s, t, disp=False):
        k = TEX.key(t, disp); s.keys.append(k); return f'\x01{k}\x02'
    def ref(s, k):
        if k not in s.refs: return '??' + k
        return s.refs[k]
    def inline(s, t):
        t = re.sub(r'(?<!\\)%.*', '', t); hold = []
        def math(x):
            hold.append(f'<span class="nw">{x[1] and html.escape(x[1])}{s.m(x[2])}{html.escape(x[3])}</span>' if x[1] or x[3] else s.m(x[2])); return f'\x03{len(hold) - 1}\x04'
        t = re.sub(r'(\(?)\$([^$]+)\$([.,:;)]*)', math, t); t = html.escape(t, False)
        def cmd(t, name, f):
            while (i := t.find('\\' + name + '{')) >= 0: c, j = braces(t, i + len(name) + 1); t = t[:i] + f(c) + t[j:]
            return t
        t = cmd(t, 'emph', lambda c: f'<em>{c}</em>'); t = cmd(t, 'textbf', lambda c: f'<strong>{c}</strong>')
        t = cmd(t, 'eqref', lambda c: '<a href="{}">({})</a>'.format(*s.ref('eq:' + c)) if ('eq:' + c) in s.refs else '??' + c)
        t = cmd(t, 'chapref', lambda c: ('<a href="{}">conventions page</a>' if s.refs['ch:' + c][1] == '0' else '<a href="{}">Chapter {}</a>').format(*s.ref('ch:' + c)) if ('ch:' + c) in s.refs else '??' + c)
        t = cmd(t, 'figref', lambda c: '<a href="{}">Figure {}</a>'.format(*s.ref('fig:' + c)) if ('fig:' + c) in s.refs else '??' + c)
        t = cmd(t, 'blau', lambda c: f'Blau ({c})'); t = cmd(t, 'lecturenotes', lambda c: f'<a rel="external" href="{html.escape(SITE["lecturenotes"], True)}">{c}</a>')
        for w, col in (('purple', 'nor'), ('green', 'sh'), ('orange', 'dt'), ('blue', 'dx'), ('magenta', 'dy')): t = cmd(t, w, lambda c, col=col: f'<b class="c-{col}">{c}</b>')
        t = t.replace('---', '—').replace('--', '–').replace('``', '“').replace("''", '”').replace("'", '’').replace('~', '\u00a0').replace(r'\%', '%').replace(r'\ ', ' ')
        bad = re.search(r'\\[a-zA-Z]+', t)
        if bad: raise SystemExit(f'{s.id}: unknown command {bad[0]} near: {t[max(0, bad.start() - 60):bad.end() + 40]}')
        return re.sub(r'\x03(\d+)\x04', lambda x: hold[int(x[1])], t)
    def equation(s, b):
        lab = re.search(r'\\label\{eq:([^}]+)\}', b); src = re.search(r'\\blau\{([^}]+)\}', b); key = '\\key' in b
        b = re.sub(r'\\label\{[^}]+\}|\\blau\{[^}]+\}|\\key\b', '', b); s.neq += 1; n = f'{s.num}.{s.neq}'; i = f'eq-{lab[1]}' if lab else f'eq-{s.neq}'
        if lab: s.refs['eq:' + lab[1]] = (f'{s.id}.html#{i}', n)
        return f'<div class="eq{" key" if key else ""}" id="{i}"><div class="eqm">{s.m(b, True)}</div><div class="no"><span>({n})</span>{f"<small>Blau ({src[1]})</small>" if src else ""}</div></div>'
    def blocks(s, t):
        out, i, buf = [], 0, ''
        def flush():
            nonlocal buf
            for p in re.split(r'\n\s*\n', buf):
                if p.strip(): out.append(f'<p>{s.inline(p.strip())}</p>')
            buf = ''
        rx = re.compile(r'\\begin\{(\w+)\}|\\\[|\\(title|lead|section|subsection|scene|live)\{')
        while x := rx.search(t, i):
            buf += t[i:x.start()]; flush()
            if x[0] == r'\[':
                j = t.index(r'\]', x.end()); out.append(f'<div class="eq"><div class="eqm">{s.m(t[x.end():j], True)}</div></div>'); i = j + 2; continue
            if x[2]:
                c, i = braces(t, x.end() - 1); k = x[2]
                if k == 'title': s.title = c; s.refs['ch:' + s.id] = (f'{s.id}.html', str(s.num))
                elif k == 'lead': out.append(f'<p class="lead">{s.inline(c)}</p>')
                elif k == 'section': s.toc.append((f's{len(s.toc) + 1}', c)); out.append(f'<h2 id="s{len(s.toc)}">{s.inline(c)}</h2>')
                elif k == 'subsection': out.append(f'<h3>{s.inline(c)}</h3>')
                else:
                    cap, i = braces(t, t.index('{', i)); s.nfig += 1; n = f'{s.num}.{s.nfig}'; s.refs['fig:' + c] = (f'{s.id}.html#fig-{c}', n)
                    note = (SRC / f'notes/{c}.tex').read_text(); assert not re.search(r'\\begin\{equation\}|\\(scene|live|section)\{', note), f'notes/{c}.tex: no numbered equations, figures or sections'
                    capt = f'<figcaption><p><b>Figure {n}.</b> {s.inline(cap)}</p><details class="der math"><summary>The mathematics of this figure</summary>{s.blocks(note)}</details></figcaption>'
                    if k == 'scene': s.scenes.append(c); out.append(f'<figure class="fig" id="fig-{c}" data-scene="{c}"><div class="stage"><div class="ov"></div><p class="wait">The model loads when you reach it.</p></div><div class="ctl"></div><div class="num"></div>{capt}</figure>')
                    else: out.append(f'<figure class="fig live" id="fig-{c}"><iframe data-src="live/{c}.html" title="{html.escape(c)} simulation"></iframe>{capt}</figure>')
                continue
            env = x[1]; end = f'\\end{{{env}}}'; n, j = 1, x.end()
            while n:
                a, b = t.find(f'\\begin{{{env}}}', j), t.index(end, j)
                if 0 <= a < b: n += 1; j = a + 1
                else: n -= 1; j = b + len(end)
            body = t[x.end():j - len(end)]; i = j; arg = ''
            if body.startswith('{'): arg, q = braces(body, 0); body = body[q:]
            if env == 'equation': out.append(s.equation(body))
            elif env in ('itemize', 'enumerate'):
                tag = 'ul' if env == 'itemize' else 'ol'; out.append(f'<{tag}>' + ''.join(f'<li>{s.blocks(q) if chr(10) + chr(10) in q.strip() or chr(92) + "[" in q else s.inline(q.strip())}</li>' for q in re.split(r'\\item\b', body)[1:]) + f'</{tag}>')
            elif env == 'derivation': out.append(f'<details class="der"><summary>{s.inline(arg)}</summary>{s.blocks(body)}</details>')
            elif env in ('remark', 'summary', 'example'): out.append(f'<aside class="{env}"><h3>{s.inline(arg)}</h3>{s.blocks(body)}</aside>')
            elif env == 'tabular':
                rows = [r for r in re.split(r'\\\\', body) if r.strip()]; out.append('<div class="tw"><table>' + ''.join('<tr>' + ''.join(f'<{"th" if not a else "td"}>{s.inline(c.strip())}</{"th" if not a else "td"}>' for c in r.split('&')) + '</tr>' for a, r in enumerate(rows)) + '</table></div>')
            else: raise SystemExit(f'{s.id}: unknown environment {env}')
        buf += t[i:]; flush(); return ''.join(out)

fill = lambda t: re.sub(r'\x01(\w+)\x02', lambda x: TEX.span(x[1]), t)
def shell(title, body, defs, cur=None, scenes=False):
    nav = ''.join(f'<li{" class=cur" if c == cur else ""}><a href="{c}.html"{" aria-current=page" if c == cur else ""}><span>{i or ''}</span>{html.escape(n)}</a></li>' for i, (c, n) in enumerate(CHAPTERS))
    return f'''<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>{html.escape(re.sub(r"[$]", "", title))}</title><meta name="description" content="{html.escape(ABOUT, True)}">{f'<meta name="author" content="{html.escape(SITE["author"], True)}">' if SITE["author"] else ""}<link rel="stylesheet" href="assets/fonts.css"><link rel="stylesheet" href="assets/style.css"></head><body>
{defs}<nav class="side"><a class="home" href="index.html">{TITLE}</a><details open><summary>Chapters</summary><ol>{nav}</ol></details></nav>
<main>{body}</main>{'<script src="assets/gl.js"></script><script src="assets/note.js"></script>' if scenes else ''}</body></html>
'''
def chapters():
    refs, src = {}, {c: (SRC / f'chapters/{c}.tex').read_text() for c, _ in CHAPTERS}
    for _ in (1, 2):                                                      # second pass knows all references
        P = []
        for n, (c, _t) in enumerate(CHAPTERS): p = Page(c, n, refs); p.html = p.blocks(src[c]); P.append(p)
    miss = re.findall(r'\?\?[\w:-]+', ''.join(p.html for p in P))
    if miss: raise SystemExit(f'undefined references: {sorted(set(miss))}')
    H = Page('index', 0, refs); H.html = H.blocks((SRC / 'chapters/index.tex').read_text()); return P, H
def updated(page, content, scenes=()):
    """UTC time at which the content of a page last changed, kept in updated.json; a build without changes keeps it."""
    f = SRC / 'updated.json'; db = json.loads(f.read_text()) if f.exists() else {}
    src = [SRC / f'scenes/{s}.js' for s in scenes]; h = hashlib.sha1(content.encode() + b''.join(p.read_bytes() for p in src if p.exists())).hexdigest()[:12]
    if db.get(page, {}).get('hash') != h:
        db[page] = dict(hash=h, time=datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%MZ')); f.write_text(json.dumps(db, indent=1, sort_keys=True) + '\n')
    return db[page]['time']
def when(t): d = datetime.strptime(t, '%Y-%m-%dT%H:%MZ'); return f'Last updated: <time datetime="{t}">{d.day} {d:%B %Y, %H:%M} UTC</time>'
def write_pages(P, H):
    times = []
    used = lambda p: list(dict.fromkeys(p.keys)); (OUT / 'index.html').parent.mkdir(exist_ok=True)
    for i, p in enumerate(P):
        nb = lambda j, w, r: f'<a rel="{r}" href="{P[j].id}.html"><small>{w}</small>{html.escape(P[j].title)}</a>' if 0 <= j < len(P) else '<span></span>'
        toc = '<nav class="toc"><ul>' + ''.join(f'<li><a href="#{a}">{p.inline(b)}</a></li>' for a, b in p.toc) + '</ul></nav>' if len(p.toc) > 1 else ''
        body = f'<header><p class="chap">{f"Chapter {p.num}" if p.num else "Before you start"}</p><h1>{html.escape(p.title)}</h1></header>' + p.html.replace('</p>', '</p>' + toc, 1) + f'<footer class="pn">{nb(i - 1, "Previous", "prev")}{nb(i + 1, "Next", "next")}</footer>'
        times.append(updated(p.id, body, p.scenes)); body += f'<p class="upd">{when(times[-1])}</p>'
        ks = used(p); (OUT / f'{p.id}.html').write_text(shell(f'{p.title} · {TITLE}', fill(body), TEX.defs(ks), p.id, bool(p.scenes) or 'class="fig live"' in p.html))
    lst = '<ol class="contents">' + ''.join(f'<li><a href="{p.id}.html"><b>{html.escape(p.title)}</b></a><p>{q}</p></li>' for p, q in ((p, H.inline(json.loads((SRC / "chapters/blurbs.json").read_text())[p.id])) for p in P)) + '</ol>'
    body = f'<header class="cover"><h1>{TITLE}</h1><p class="sub">{SUB}</p></header>' + H.html.replace('<p>[contents]</p>', lst)
    say = (f'By {html.escape(SITE["author"])}. ' if SITE['author'] else '') + 'Text, figures and models: <a rel="license" href="https://creativecommons.org/licenses/by/4.0/">CC BY 4.0</a>. Code: <a href="LICENSE-MIT.txt">MIT licence</a>. The fonts keep their own licence.'
    times.append(updated('index', body)); body += f'<footer class="lic"><p>{when(max(times))}</p><p>{say}</p></footer>'
    TEX.run(); (OUT / 'index.html').write_text(shell(TITLE, fill(body), TEX.defs(used(H)), None, bool(H.scenes)))

# ---------------------------------------------------------------- 3D scenes and simulations
NUM = Page('scene', 0, {})
def label(t):                                                             # text with $math$ -> html with formula placeholders for note.js
    return re.sub(r'\$([^$]+)\$', lambda x: f'<i data-m="{TEX.key(x[1])}"></i>', html.escape(t, False))
def scenes():
    from scenes import registry; from pack import pack; jobs = {}
    for name, fn in registry.SCENES.items():
        S = fn(); seen = []
        def key(t): k = TEX.key(t); seen.append(k); return k
        def lab(t): h = label(t); seen.extend(re.findall(r'data-m="(\w+)"', h)); return h
        for f in S['frames']:
            for l in f['labels'].values(): l['t'] = key(l['t'])
            f['num'] = [[key(a), b] for a, b in f.get('num', [])]
        for c in S['controls']: c['label'] = lab(c['label']); c['values'] = [lab(v) for v in c.get('values', [])]
        jobs[name] = (S, seen); print('scene', name, len(S['frames']), 'frames')
    js = {}
    for f in sorted((SRC / 'scenes').glob('*.js')):
        seen = []; t = f.read_text(); t = (SRC / 'hill.js').read_text() + t if t.startswith('//@hill') else t
        def rep(x): k = TEX.key(x[1]); seen.append(k); return json.dumps(k)
        def rl(x): h = label(x[1]); seen.extend(re.findall(r'data-m="(\w+)"', h)); return json.dumps(h)
        t = re.sub(r'tex`([^`]*)`', rep, t); t = re.sub(r'txt`([^`]*)`', rl, t); js[f.stem] = (t, seen); print('scene', f.stem, '(computed in the page)')
    TEX.run(); D = OUT / 'scenes'; shutil.rmtree(D, ignore_errors=True); D.mkdir()
    js_ = lambda o: json.dumps(o, separators=(',', ':'), allow_nan=False)
    for n, (S, seen) in jobs.items():
        if S.pop('split', 0):                                             # a file for each value of the first control, see note.js
            k = len(S['controls'][0]['values']); F = S.pop('frames'); q = len(F)//k; S['parts'] = k
            for i in range(k): (D / f'{n}-{i}.js').write_text(f'PART({json.dumps(n)},{i},{js_(pack(dict(frames=F[i*q:(i + 1)*q])))});')
        else: S = pack(S)
        (D / f'{n}.js').write_text(f'SCENE({json.dumps(n)},{js_(TEX.table(dict.fromkeys(seen)))},{js_(S)},{js_(TEX.shapes(dict.fromkeys(seen)))});')
    for n, (t, seen) in js.items(): (D / f'{n}.js').write_text(f'SCENE({json.dumps(n)},{js_(TEX.table(dict.fromkeys(seen)))},(()=>{{{t}}})(),{js_(TEX.shapes(dict.fromkeys(seen)))});')
def live():
    D = OUT / 'live'; D.mkdir(exist_ok=True); shell_ = (SRC / 'live/shell.html').read_text(); pages = {}
    for f in sorted((SRC / 'live').glob('*.html')):
        if f.stem == 'shell': continue
        ks = []; b, scr = f.read_text().split('<script>', 1)
        def r(x): k = TEX.key(x[1]); ks.append(k); return f'\x01{k}\x02'
        b = re.sub(r'\$([^$]+)\$', r, b); scr = re.sub(r'«([^»]+)»', lambda x: f'\x05{r(x)[1:-1]}\x06', scr); pages[f.stem] = (b, scr, ks)      # «math» inside strings of the script
    TEX.run()
    for n, (b, scr, ks) in pages.items(): (D / f'{n}.html').write_text(shell_.replace('<!--BODY-->', TEX.defs(dict.fromkeys(ks)) + fill(b) + '<script>' + re.sub(r'\x05(\w+)\x06', lambda x: TEX.span(x[1]).replace(chr(92), '&#92;'), scr)))
def assets():
    A = OUT / 'assets'; A.mkdir(parents=True, exist_ok=True)
    for f in ('style.css', 'note.js', 'gl.js'): shutil.copy(SRC / f, A / f)
    if not (A / 'fonts.css').exists():                                    # inside the CSS, because browsers block separate font files for pages opened from disk
        from base64 import b64encode; from fontTools.ttLib import TTFont; css = ''
        for w, d in (('regular', 'font-weight:400'), ('italic', 'font-weight:400;font-style:italic'), ('bold', 'font-weight:600 800')):
            p = subprocess.run(['kpsewhich', f'lmroman10-{w}.otf'], capture_output=True, text=True, check=True).stdout.strip(); F = TTFont(p); F.flavor = 'woff'; t = CACHE / 'f.woff'; F.save(t)
            css += f'@font-face{{font-family:LM;{d};font-display:swap;src:url(data:font/woff;base64,{b64encode(t.read_bytes()).decode()}) format("woff")}}\n'
        (A / 'fonts.css').write_text('/* Latin Modern Roman by the GUST e-foundry, GUST Font License */\n' + css)
def licence():                                                             # the copyright line follows site.json
    (OUT / 'LICENSE-MIT.txt').write_text((SRC / 'mit.txt').read_text().replace('@YEAR@', SITE['year']).replace('@OWNER@', SITE['author'] or f'the author of "{TITLE}"'))
def stamp(): return hashlib.sha1(MACROS.encode() + (SRC / 'hill.js').read_bytes() + (SRC / 'pack.py').read_bytes() + (SRC / 'build.py').read_bytes() + b''.join(f.read_bytes() for f in sorted((SRC / 'scenes').glob('*.*')) if f.suffix in ('.py', '.js'))).hexdigest()
if __name__ == '__main__':
    P, H = chapters(); assets(); licence(); TEX.run(); write_pages(P, H); print('chapters', len(P) - 1, 'figures', sum(p.nfig for p in P), 'equations', sum(p.neq for p in P))
    if sys.argv[1:] != ['text']:
        live(); st = CACHE / 'scenes.stamp'
        if not st.exists() or st.read_text() != stamp() or 'all' in sys.argv: scenes(); st.write_text(stamp())
    have = {re.sub(r'-\d+$', '', f.stem) for f in (OUT / 'scenes').glob('*.js')}; need = {s for p in [*P, H] for s in p.scenes}
    if need - have: raise SystemExit(f'figures without a scene: {need - have}')
    if have - need: print('scenes not used in any chapter:', sorted(have - need))
