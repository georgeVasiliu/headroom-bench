#!/usr/bin/env python3
"""Verifier for intercal: Latin square of order 20, maximise the number of intercalates.
Exact integer arithmetic. Usage: python3 verify.py <solution_file>"""
import sys, os, re

MAX_BYTES = 200000
N = 20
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
    if len(rows) != N:
        return "INVALID expected %d non-empty lines, got %d" % (N, len(rows))
    L = []
    for ln, t in rows:
        if len(t) != N:
            return "INVALID line %d: expected %d tokens" % (ln, N)
        r = []
        for s in t:
            if not TOK.match(s):
                return "INVALID line %d: bad integer token" % ln
            v = int(s)
            if not (0 <= v < N):
                return "INVALID line %d: symbol out of range" % ln
            r.append(v)
        if len(set(r)) != N:
            return "INVALID line %d: repeated symbol in row" % ln
        L.append(r)
    for c in range(N):
        if len(set(L[r][c] for r in range(N))) != N:
            return "INVALID repeated symbol in column %d" % (c + 1)
    cnt = 0
    for r1 in range(N):
        a = L[r1]
        for r2 in range(r1 + 1, N):
            b = L[r2]
            for c1 in range(N):
                x = a[c1]
                y = b[c1]
                for c2 in range(c1 + 1, N):
                    if a[c2] == y and b[c2] == x:
                        cnt += 1
    return "SCORE %d" % cnt

if __name__ == '__main__':
    try:
        out = main()
    except Exception as e:
        out = "INVALID internal error while checking (%s)" % type(e).__name__
    print(out)
