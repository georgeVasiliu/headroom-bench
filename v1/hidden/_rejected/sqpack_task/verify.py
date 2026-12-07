#!/usr/bin/env python3
"""Verifier for sqpack: pack squares of pairwise distinct integer sides (sides 1..22) into a 45 x 45 square, maximise covered area.
Exact integer arithmetic. Usage: python3 verify.py <solution_file>"""
import sys, os, re

MAX_BYTES = 200000
N = 45
SMAX = 22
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
    sq = []
    for ln, t in rows:
        if len(t) != 3:
            return "INVALID line %d: expected 3 tokens" % ln
        for s in t:
            if not TOK.match(s):
                return "INVALID line %d: bad integer token" % ln
        x, y, s = int(t[0]), int(t[1]), int(t[2])
        if s < 1 or s > SMAX:
            return "INVALID line %d: side must be between 1 and %d" % (ln, SMAX)
        if x + s > N or y + s > N:
            return "INVALID line %d: square sticks out of the board" % ln
        sq.append((x, y, s, ln))
        if len(sq) > SMAX:
            return "INVALID too many squares"
    if not sq:
        return "INVALID no squares"
    if len(set(q[2] for q in sq)) != len(sq):
        return "INVALID two squares have the same side length"
    for i in range(len(sq)):
        x1, y1, s1, l1 = sq[i]
        for j in range(i + 1, len(sq)):
            x2, y2, s2, l2 = sq[j]
            if x1 < x2 + s2 and x2 < x1 + s1 and y1 < y2 + s2 and y2 < y1 + s1:
                return "INVALID squares on lines %d and %d overlap" % (l1, l2)
    return "SCORE %d" % sum(q[2] * q[2] for q in sq)

if __name__ == '__main__':
    try:
        out = main()
    except Exception as e:
        out = "INVALID internal error while checking (%s)" % type(e).__name__
    print(out)
