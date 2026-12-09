#!/usr/bin/env python3
"""Verifier for tricover: 31 x 16 array over {0,1,2}, maximise the number of covered (column triple, value triple) combinations.
Exact integer arithmetic. Usage: python3 verify.py <solution_file>"""
import sys, os, re

MAX_BYTES = 200000
R = 31
K = 16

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
    if len(rows) != R:
        return "INVALID expected %d non-empty lines, got %d" % (R, len(rows))
    M = []
    for ln, t in rows:
        if len(t) != K:
            return "INVALID line %d: expected %d tokens" % (ln, K)
        r = []
        for s in t:
            if s not in ('0', '1', '2'):
                return "INVALID line %d: bad token" % ln
            r.append(int(s))
        M.append(r)
    cols = [[M[r][c] for r in range(R)] for c in range(K)]
    total = 0
    for i in range(K):
        ci = cols[i]
        for j in range(i + 1, K):
            cj = cols[j]
            pair = [9 * ci[r] + 3 * cj[r] for r in range(R)]
            for l in range(j + 1, K):
                cl = cols[l]
                total += len(set([pair[r] + cl[r] for r in range(R)]))
    return "SCORE %d" % total

if __name__ == '__main__':
    try:
        out = main()
    except Exception as e:
        out = "INVALID internal error while checking (%s)" % type(e).__name__
    print(out)
