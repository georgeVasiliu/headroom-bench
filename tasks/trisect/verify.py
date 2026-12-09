#!/usr/bin/env python3
"""Verifier for trisect: subset of the 23x23 grid with no P + 2Q = 3R.
Exact integer arithmetic. Usage: python3 verify.py <solution_file>"""
import sys, os, re

N = 23
MAX_BYTES = 200000
TOK = re.compile(r'[0-9]{1,4}\Z')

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
    pts = []
    for i, ln in enumerate(text.splitlines()):
        t = ln.split()
        if not t:
            continue
        if len(t) != 2:
            return "INVALID line %d: expected 2 tokens" % (i + 1)
        if not (TOK.match(t[0]) and TOK.match(t[1])):
            return "INVALID line %d: bad integer token" % (i + 1)
        a, b = int(t[0]), int(t[1])
        if not (0 <= a < N and 0 <= b < N):
            return "INVALID line %d: point outside the grid" % (i + 1)
        pts.append((a, b))
        if len(pts) > N * N:
            return "INVALID too many points"
    if not pts:
        return "INVALID no points"
    S = set(pts)
    if len(S) != len(pts):
        return "INVALID duplicate point"
    for P in pts:
        for Q in pts:
            if P == Q:
                continue
            sx = P[0] + 2 * Q[0]
            sy = P[1] + 2 * Q[1]
            if sx % 3 == 0 and sy % 3 == 0 and (sx // 3, sy // 3) in S:
                return "INVALID forbidden triple P=(%d,%d) Q=(%d,%d) R=(%d,%d)" % (
                    P[0], P[1], Q[0], Q[1], sx // 3, sy // 3)
    return "SCORE %d" % len(pts)

if __name__ == '__main__':
    try:
        out = main()
    except Exception as e:
        out = "INVALID internal error while checking (%s)" % type(e).__name__
    print(out)
