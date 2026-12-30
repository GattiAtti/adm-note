"""Compact, lossless storage of the models computed beforehand.  note.js holds the decoder.

Coordinates are rounded to four decimals when a model is made.  Here each becomes an integer (value * 10^4), each integer is
predicted from its neighbours in the grid, and only the error of the prediction is stored.  Decoding gives back the same integers.

  block of numbers   'pq' + text: differences of order p between rows and q within a row, then one or more characters per number
  surface            n = [rows, columns], blocks x, y, z and c (colour values)
  lines              n = [curves, points] or a list of curve lengths, blocks x, y, z;   markers: n = [1, points]
  mesh3d             arrows a = [[foot, vector, radius of the shaft, length of the head], ...], cones k = [[tip, height], ...], or vertices x, y, z with faces f
  frames             each frame lists the numbers of its traces; equal traces are stored once"""
import json
import numpy as np

SAFE = [chr(c) for c in range(35, 127) if chr(c) not in '\\<`$&']      # characters that need no escape in a script
LOW = 64; HIGH = len(SAFE) - LOW                                        # LOW characters end a number, HIGH ones say that more follows

def text(v):                                                            # integers -> characters; small ones take one character
    v = np.where(v < 0, -2*v - 1, 2*v); out = []
    for n in v.tolist():
        if n < LOW: out.append(SAFE[n]); continue
        s = SAFE[n % LOW]; n = n//LOW - 1
        while True:
            s = SAFE[LOW + n % HIGH] + s; n = n//HIGH - 1
            if n < 0: break
        out.append(s)
    return ''.join(out)
def numbers(t):
    out, hi, at = [], -1, {c: i for i, c in enumerate(SAFE)}
    for c in t:
        k = at[c]
        if k >= LOW: hi = (hi + 1)*HIGH + k - LOW
        else: n = (hi + 1)*LOW + k; hi = -1; out.append(-(n + 1)//2 if n & 1 else n//2)
    return np.array(out, dtype=np.int64)

def diff(a, p, q):
    for _ in range(p): a = np.vstack([a[:1], np.diff(a, axis=0)])
    for _ in range(q): a = np.hstack([a[:, :1], np.diff(a, axis=1)])
    return a
def summed(a, p, q):
    for _ in range(q): a = np.cumsum(a, axis=1)
    for _ in range(p): a = np.cumsum(a, axis=0)
    return a
def block(a):
    v = np.atleast_2d(np.asarray(a, float))*1e4; k = np.rint(v).astype(np.int64); assert abs(v - k).max() < 1e-6, 'more than four decimals'
    best = min((sum(np.log2(1 + 2*abs(d := diff(k, p, q))).ravel()) + .01*(p + q), p, q) for p in range(min(3, len(k))) for q in range(min(4, k.shape[1])))
    t = f'{best[1]}{best[2]}' + text(diff(k, *best[1:]).ravel()); assert (summed(numbers(t[2:]).reshape(k.shape), *best[1:]) == k).all(); return t

def pack_trace(t):
    t = dict(t)
    if t['type'] == 'surface':
        t['n'] = [len(t['x']), len(t['x'][0])]
        for k in 'xyz': t[k] = block(t[k])
        if 'surfacecolor' in t: t['c'] = block(t.pop('surfacecolor'))
    elif t['type'] == 'scatter3d':
        if t['mode'] == 'markers': t['n'] = [1, len(t['x'])]; t.update({k: block(t[k]) for k in 'xyz'})
        else:
            ends = [i for i, v in enumerate(t['x']) if v is None]; starts = [0] + [e + 1 for e in ends[:-1]]; L = [e - s for s, e in zip(starts, ends)]; assert ends[-1] == len(t['x']) - 1
            if len(set(L)) == 1: t['n'] = [len(L), L[0]]; t.update({k: block([t[k][s:e] for s, e in zip(starts, ends)]) for k in 'xyz'})
            else: t['l'] = L; t.update({k: block([v for v in t[k] if v is not None]) for k in 'xyz'})
    else: assert not ('x' in t and ('a' in t or 'k' in t)), 'arrows and free meshes go into separate traces'
    return t
def pack(S):
    seen, T = {}, []
    def number(t):
        k = json.dumps(t, separators=(',', ':'), sort_keys=True)
        if k not in seen: seen[k] = len(T); T.append(pack_trace(t))
        return seen[k]
    F = [{**f, 'traces': [number(t) for t in f['traces']]} for f in S['frames']]
    for f in F:
        if 'colours' in f: f['colours'] = [block(c) for c in f['colours']]
    return {**S, 'frames': F, 'T': T}
