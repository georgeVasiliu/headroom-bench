#!/usr/bin/env python3
"""Verifier for dvec: permutation of length 33, maximise the number of distinct displacement vectors.
Exact integer arithmetic. Usage: python3 verify.py <solution_file>"""
import sys, os, re

MAX_BYTES = 200000
N = 33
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
    vecs = set()
    for i in range(N):
        for j in range(i + 1, N):
            vecs.add((j - i, p[j] - p[i]))
    return "SCORE %d" % len(vecs)

if __name__ == '__main__':
    try:
        out = main()
    except Exception as e:
        out = "INVALID internal error while checking (%s)" % type(e).__name__
    print(out)
