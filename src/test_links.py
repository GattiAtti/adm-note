#!/usr/bin/env python3
"""Checks on the built note: links and anchors, no network access, no private data, no leftover markup."""
import getpass, re, socket, sys
from pathlib import Path
O = Path(__file__).resolve().parent.parent; bad = []; pages = {p.name: p.read_text() for p in O.glob('*.html')}; ids = {n: set(re.findall(r'\bid="([^"]+)"', t)) for n, t in pages.items()}
for n, t in pages.items():
    for u in re.findall(r'(?:href|src)="([^"]+)"', t):
        if u.startswith('https://') and f'<a rel="license" href="{u}"' in t: continue                 # a link for the reader, nothing is loaded
        if re.match(r'https?:|//|data:', u): bad.append(f'{n}: external {u}'); continue
        f, _, a = u.partition('#'); f = f or n
        if not (O / f).exists(): bad.append(f'{n}: missing file {u}')
        elif a and f in ids and a not in ids[f]: bad.append(f'{n}: missing anchor {u}')
    if len(re.findall(r'\bid="([^"]+)"', t)) != len(ids[n]): bad.append(f'{n}: duplicate id')
    plain = re.sub(r'<[^>]+>', ' ', re.sub(r'<(svg|script|style)\b.*?</\1>', ' ', t, flags=re.S))
    for m in re.findall(r'.{0,30}(?:\\[a-zA-Z]+|\$|\?\?|[α-ωΑ-Ω∂∇√∫²³]).{0,30}', plain): bad.append(f'{n}: formula or markup left in the text: {m!r}')
    for m in re.findall(r'.{0,30}\b(?:chat-\d+|lc-\d+|devp|we discussed|this session)\b.{0,30}', plain): bad.append(f'{n}: not textbook language: {m!r}')
# personal data: names of this computer and its user (also in parts), e-mail addresses, home folders.  Binary files are searched as well.
import subprocess
git = [subprocess.run(['git', 'config', '--global', k], capture_output=True, text=True).stdout.strip() for k in ('user.name', 'user.email')]
real = [q for q in Path('/etc/passwd').read_text().splitlines() if q.startswith(getpass.getuser() + ':')] if Path('/etc/passwd').exists() else []
words = {w.lower() for s in [Path.home().name, getpass.getuser(), socket.gethostname(), *git, *[q.split(':')[4] for q in real]] for w in [s, *re.split(r'[^A-Za-z0-9]+', s)] if len(w) > 4} - {'gattiatti', 'gmail', 'users', 'noreply', 'github'}
for f in O.rglob('*'):
    if f.is_dir() or {'.cache', '__pycache__', '.git'} & set(f.parts): continue
    if f.is_symlink(): bad.append(f'{f.relative_to(O)}: is a link to another file'); continue
    raw = f.read_bytes(); t = raw.decode('utf-8', 'replace'); low = t.lower()
    if f.name != 'plotly.min.js':
        if any(w in low or w in f.name.lower() for w in words): bad.append(f'{f.relative_to(O)}: contains a name of this computer or its user')
        if re.search(r'(/home/|/Users/|C:\\Users\\)\w', t) and f.name != 'test_links.py': bad.append(f'{f.relative_to(O)}: contains a home folder')
        if f.name != 'THIRD-PARTY.md' and re.search(r'\b[\w.+-]+@[\w-]+(?:\.[\w-]+)*\.[a-z]{2,}\b(?![(\[]|\.\w)', re.sub(r'base64,[\w+/=]+', '', t)): bad.append(f'{f.relative_to(O)}: contains an e-mail address')
    if f.name != 'plotly.min.js' and f.suffix in ('.html', '.js', '.css', '.py'):
        for u in re.findall(r'(?:src|href)=["\'](https?://[^"\']+)|url\((https?://[^)]+)|@import[^;]+|fetch\([^)]*\)', re.sub(r'<a rel="license"[^>]*>', '', t)):
            if any(u): bad.append(f'{f.relative_to(O)}: loads from the network')
        if re.search(r'\.\./\.\./(outputs|context)|outputs/', t) and f.name != 'test_links.py': bad.append(f'{f.relative_to(O)}: refers to files outside the note')
print('\n'.join(bad) or f'{len(pages)} pages: links, privacy and text clean'); sys.exit(bool(bad))
