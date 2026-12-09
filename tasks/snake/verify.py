#!/usr/bin/env python3
"""Verifier for snake: longest induced path in the torus grid graph Z_7 x Z_8 x Z_9.
Exact integer arithmetic. Usage: python3 verify.py <solution_file>"""
import sys, os, re

MAX_BYTES = 200000
DIMS = (7, 8, 9)
TOK = re.compile(r'[0-9]{1,3}\Z')

def read_rows(argv):
    """Returns (rows, None) or (None, error). rows = list of (line_no, tokens) for non-empty lines."""
    if len(argv) != 2:
        return None, "INVALID usage: verify.py <solution_file>"
    path = argv[1]
    if not os.path.isfile(path):
        return None, "INVALID file not found"
    if os.path.getsize(path) > MAX_BYTES:
        return None, "INVALID file too large"
    with open(path, 'rb') as f:
        raw = f.read(MAX_BYTES + 1)
    if len(raw) > MAX_BYTES:
        return None, "INVALID file too large"
    try:
        text = raw.decode('ascii')
    except UnicodeDecodeError:
        return None, "INVALID non-ASCII content"
    rows = []
    for i, ln in enumerate(text.split('\n')):
        t = ln.split()
        if t:
            rows.append((i + 1, t))
    return rows, None

def main():
    rows, err = read_rows(sys.argv)
    if err:
        return err
    nv = DIMS[0] * DIMS[1] * DIMS[2]
    P = []
    for ln, t in rows:
        if len(t) != 3:
            return "INVALID line %d: expected 3 tokens" % ln
        v = []
        for k in range(3):
            if not TOK.match(t[k]):
                return "INVALID line %d: bad integer token" % ln
            x = int(t[k])
            if not (0 <= x < DIMS[k]):
                return "INVALID line %d: coordinate out of range" % ln
            v.append(x)
        P.append(tuple(v))
        if len(P) > nv:
            return "INVALID too many vertices"
    if not P:
        return "INVALID no vertices"
    pos = {}
    for i, v in enumerate(P):
        if v in pos:
            return "INVALID vertex repeated (entries %d and %d)" % (pos[v] + 1, i + 1)
        pos[v] = i
    def nbrs(v):
        out = set()
        for k in range(3):
            for d in (1, -1):
                w = list(v)
                w[k] = (w[k] + d) % DIMS[k]
                out.add(tuple(w))
        return out
    for i, v in enumerate(P):
        nb = nbrs(v)
        if i + 1 < len(P) and P[i + 1] not in nb:
            return "INVALID entries %d and %d are not adjacent" % (i + 1, i + 2)
        for w in nb:
            j = pos.get(w)
            if j is not None and abs(j - i) != 1:
                return "INVALID chord: entries %d and %d are adjacent in the graph" % (min(i, j) + 1, max(i, j) + 1)
    return "SCORE %d" % len(P)

if __name__ == '__main__':
    try:
        out = main()
    except Exception as e:
        out = "INVALID internal error while checking (%s)" % type(e).__name__
    print(out)
