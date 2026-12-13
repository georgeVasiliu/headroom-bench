#!/usr/bin/env python3
"""Verifier for acorr: binary sequence of length 178, minimise the sum of squared aperiodic autocorrelations.
Exact integer arithmetic. Usage: python3 verify.py <solution_file>"""
import sys, os, re

MAX_BYTES = 200000
N = 178
SCALE = 10 ** 6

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
    a = []
    for ch in s:
        if ch == '+':
            a.append(1)
        elif ch == '-':
            a.append(-1)
        else:
            return "INVALID bad symbol (only + and - are allowed)"
    E = 0
    for k in range(1, N):
        c = 0
        for i in range(N - k):
            c += a[i] * a[i + k]
        E += c * c
    # E >= 1 always, because C_{N-1} = +-1
    return "SCORE %d" % ((SCALE * N * N) // (2 * E))

if __name__ == '__main__':
    try:
        out = main()
    except Exception as e:
        out = "INVALID internal error while checking (%s)" % type(e).__name__
    print(out)
