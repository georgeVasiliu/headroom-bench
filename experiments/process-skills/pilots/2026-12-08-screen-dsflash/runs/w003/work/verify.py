#!/usr/bin/env python3
"""Verifier for lpack: 28 circles in an L-shaped region, maximize sum of radii.
Exact rational arithmetic, zero tolerance. Usage: python3 verify.py <solution_file>"""
import sys, os, re
from fractions import Fraction

N = 28
MAX_BYTES = 200000
W, H = 2, Fraction(8, 5)          # bounding box [0,2] x [0,1.6]
TOK = re.compile(r'[+-]?[0-9]{1,3}(\.[0-9]{1,25})?\Z')

def main():
    if len(sys.argv) != 2:
        return "INVALID usage: verify.py <solution_file>"
    path = sys.argv[1]
    if not os.path.isfile(path):
        return "INVALID file not found"
    if os.path.getsize(path) > MAX_BYTES:
        return "INVALID file too large"
    with open(path, 'rb') as f:
        raw = f.read(MAX_BYTES + 1)
    if len(raw) > MAX_BYTES:
        return "INVALID file too large"
    try:
        text = raw.decode('ascii')
    except UnicodeDecodeError:
        return "INVALID non-ASCII content"
    lines = [ln.split() for ln in text.splitlines()]
    lines = [t for t in lines if t]
    if len(lines) != N:
        return "INVALID expected %d non-empty lines, got %d" % (N, len(lines))
    C = []
    for i, t in enumerate(lines):
        if len(t) != 3:
            return "INVALID line %d: expected 3 tokens" % (i + 1)
        vals = []
        for s in t:
            if not TOK.match(s):
                return "INVALID line %d: bad number token" % (i + 1)
            vals.append(Fraction(s))
        C.append(tuple(vals))
    for i, (x, y, r) in enumerate(C):
        if r <= 0:
            return "INVALID circle %d: radius not positive" % (i + 1)
        if x - r < 0 or y - r < 0 or x + r > W or y + r > H:
            return "INVALID circle %d: outside bounding box" % (i + 1)
        dx = 1 - x if x < 1 else 0
        dy = 1 - y if y < 1 else 0
        if dx * dx + dy * dy < r * r:
            return "INVALID circle %d: enters the removed corner region" % (i + 1)
    for i in range(N):
        xi, yi, ri = C[i]
        for j in range(i + 1, N):
            xj, yj, rj = C[j]
            if (xi - xj) ** 2 + (yi - yj) ** 2 < (ri + rj) ** 2:
                return "INVALID circles %d and %d overlap" % (i + 1, j + 1)
    total = sum(r for _, _, r in C)
    return "SCORE %.12f" % float(total)

if __name__ == '__main__':
    try:
        out = main()
    except Exception as e:
        out = "INVALID internal error while checking (%s)" % type(e).__name__
    print(out)
