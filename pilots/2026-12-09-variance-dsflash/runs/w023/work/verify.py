#!/usr/bin/env python3
"""Verifier for apdisc: +-1 sequence of length 650, minimise the sum of squared partial sums along all homogeneous arithmetic progressions.
Exact integer arithmetic. Usage: python3 verify.py <solution_file>"""
import sys, os, re

MAX_BYTES = 200000
N = 650
SCALE = 10 ** 9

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
    s = ''.join(''.join(t) for ln, t in rows)
    if len(s) != N:
        return "INVALID expected %d symbols, got %d" % (N, len(s))
    x = [0]
    for ch in s:
        if ch == '+':
            x.append(1)
        elif ch == '-':
            x.append(-1)
        else:
            return "INVALID bad symbol (only + and - are allowed)"
    E = 0
    for d in range(1, N + 1):
        t = 0
        for i in range(d, N + 1, d):
            t += x[i]
            E += t * t
    # E >= 1 always (the term d = 1, m = 1 contributes 1)
    return "SCORE %d" % (SCALE // E)

if __name__ == '__main__':
    try:
        out = main()
    except Exception as e:
        out = "INVALID internal error while checking (%s)" % type(e).__name__
    print(out)
