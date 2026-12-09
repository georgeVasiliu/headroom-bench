#!/usr/bin/env python3
"""Verifier for zdet: 23x23 matrix, zero diagonal, +-1 off-diagonal, maximize
|det|. Exact integer arithmetic (fraction-free elimination).
Usage: python3 verify.py <solution_file>"""
import sys, os

N = 23
MAX_BYTES = 200000

def exact_det(M):
    """Bareiss fraction-free determinant of an integer matrix."""
    M = [row[:] for row in M]
    n = len(M)
    sign = 1
    prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            piv = -1
            for i in range(k + 1, n):
                if M[i][k] != 0:
                    piv = i
                    break
            if piv < 0:
                return 0
            M[k], M[piv] = M[piv], M[k]
            sign = -sign
        mk = M[k]
        for i in range(k + 1, n):
            mi = M[i]
            for j in range(k + 1, n):
                mi[j] = (mi[j] * mk[k] - mi[k] * mk[j]) // prev
        prev = mk[k]
    return sign * M[n - 1][n - 1]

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
    rows = [ln.split() for ln in text.splitlines()]
    rows = [t for t in rows if t]
    if len(rows) != N:
        return "INVALID expected %d non-empty lines, got %d" % (N, len(rows))
    val = {'0': 0, '1': 1, '+1': 1, '-1': -1}
    M = []
    for i, t in enumerate(rows):
        if len(t) != N:
            return "INVALID row %d: expected %d entries" % (i + 1, N)
        r = []
        for j, s in enumerate(t):
            if s not in val:
                return "INVALID row %d: bad token" % (i + 1)
            v = val[s]
            if i == j and v != 0:
                return "INVALID row %d: diagonal entry must be 0" % (i + 1)
            if i != j and v == 0:
                return "INVALID row %d col %d: off-diagonal entry must be 1 or -1" % (i + 1, j + 1)
            r.append(v)
        M.append(r)
    return "SCORE %d" % abs(exact_det(M))

if __name__ == '__main__':
    try:
        out = main()
    except Exception as e:
        out = "INVALID internal error while checking (%s)" % type(e).__name__
    print(out)
