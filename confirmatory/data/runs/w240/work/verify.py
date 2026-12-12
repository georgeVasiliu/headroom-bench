#!/usr/bin/env python3
"""Verifier for polypack: pack copies of a fixed heptomino (rotations and reflections allowed) into a 47 x 47 board.
Exact integer arithmetic. Usage: python3 verify.py <solution_file>"""
import sys, os, re

MAX_BYTES = 200000
N = 47
PIECE = ((0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (2, 0), (2, 1))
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
    def norm(cells):
        mx = min(c[0] for c in cells)
        my = min(c[1] for c in cells)
        return tuple(sorted((c[0] - mx, c[1] - my) for c in cells))
    shapes = set()
    cur = list(PIECE)
    for _ in range(4):
        cur = [(y, -x) for (x, y) in cur]
        shapes.add(norm(cur))
        shapes.add(norm([(-x, y) for (x, y) in cur]))
    if len(rows) > (N * N) // len(PIECE):
        return "INVALID too many pieces"
    if not rows:
        return "INVALID no pieces"
    used = set()
    for ln, t in rows:
        if len(t) != 2 * len(PIECE):
            return "INVALID line %d: expected %d tokens" % (ln, 2 * len(PIECE))
        for s in t:
            if not TOK.match(s):
                return "INVALID line %d: bad integer token" % ln
        v = [int(s) for s in t]
        cells = [(v[2 * i], v[2 * i + 1]) for i in range(len(PIECE))]
        for (x, y) in cells:
            if not (0 <= x < N and 0 <= y < N):
                return "INVALID line %d: cell outside the board" % ln
        if len(set(cells)) != len(PIECE):
            return "INVALID line %d: repeated cell within a piece" % ln
        if norm(cells) not in shapes:
            return "INVALID line %d: cells do not form a copy of the piece" % ln
        for c in cells:
            if c in used:
                return "INVALID line %d: cell (%d,%d) already covered by an earlier piece" % (ln, c[0], c[1])
            used.add(c)
    return "SCORE %d" % len(rows)

if __name__ == '__main__':
    try:
        out = main()
    except Exception as e:
        out = "INVALID internal error while checking (%s)" % type(e).__name__
    print(out)
