#!/usr/bin/env python3
"""Verifier for sumprod: 100 distinct positive integers, minimise |A+A| + |A*A|.
Exact integer arithmetic. Usage: python3 verify.py <solution_file>"""
import sys, os, re

MAX_BYTES = 200000
N = 100
LIMIT = 10 ** 9
TOK = re.compile(r'[0-9]{1,10}\Z')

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
    if len(rows) != N:
        return "INVALID expected %d non-empty lines, got %d" % (N, len(rows))
    A = []
    for ln, t in rows:
        if len(t) != 1:
            return "INVALID line %d: expected 1 token" % ln
        if not TOK.match(t[0]):
            return "INVALID line %d: bad integer token" % ln
        v = int(t[0])
        if not (1 <= v <= LIMIT):
            return "INVALID line %d: value out of range" % ln
        A.append(v)
    if len(set(A)) != N:
        return "INVALID repeated value"
    sums = set()
    prods = set()
    for i in range(N):
        for j in range(i, N):
            sums.add(A[i] + A[j])
            prods.add(A[i] * A[j])
    return "SCORE %d" % (N * (N + 1) - len(sums) - len(prods))

if __name__ == '__main__':
    try:
        out = main()
    except Exception as e:
        out = "INVALID internal error while checking (%s)" % type(e).__name__
    print(out)
