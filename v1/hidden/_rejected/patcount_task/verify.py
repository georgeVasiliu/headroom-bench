#!/usr/bin/env python3
"""Verifier for patcount: permutation of length 22, maximise the number of distinct order patterns of length 8 it contains.
Exact integer arithmetic. Usage: python3 verify.py <solution_file>"""
import sys, os, re

MAX_BYTES = 200000
N = 22
K = 8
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
    from itertools import combinations
    toks = [s for ln, t in rows for s in t]
    if len(toks) != N:
        return "INVALID expected %d integers, got %d" % (N, len(toks))
    p = []
    for s in toks:
        if not TOK.match(s):
            return "INVALID bad integer token"
        v = int(s)
        if not (1 <= v <= N):
            return "INVALID value out of range"
        p.append(v)
    if len(set(p)) != N:
        return "INVALID repeated value (not a permutation)"
    seen = set()
    for sub in combinations(p, K):
        # order pattern of the subsequence, encoded as the tuple of positions sorted by value
        seen.add(tuple(sorted(range(K), key=sub.__getitem__)))
    return "SCORE %d" % len(seen)

if __name__ == '__main__':
    try:
        out = main()
    except Exception as e:
        out = "INVALID internal error while checking (%s)" % type(e).__name__
    print(out)
