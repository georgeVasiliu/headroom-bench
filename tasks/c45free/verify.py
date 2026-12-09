#!/usr/bin/env python3
"""Verifier for c45free: graph on 77 vertices with no 4-cycle and no 5-cycle,
maximize edges. Exact. Usage: python3 verify.py <solution_file>"""
import sys, os, re

N = 77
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
    edges = set()
    adj = [set() for _ in range(N)]
    for i, ln in enumerate(text.splitlines()):
        t = ln.split()
        if not t:
            continue
        if len(t) != 2:
            return "INVALID line %d: expected 2 tokens" % (i + 1)
        if not (TOK.match(t[0]) and TOK.match(t[1])):
            return "INVALID line %d: bad integer token" % (i + 1)
        u, v = int(t[0]), int(t[1])
        if not (0 <= u < N and 0 <= v < N):
            return "INVALID line %d: vertex out of range" % (i + 1)
        if u == v:
            return "INVALID line %d: loop" % (i + 1)
        e = (min(u, v), max(u, v))
        if e in edges:
            return "INVALID line %d: duplicate edge" % (i + 1)
        edges.add(e)
        adj[u].add(v)
        adj[v].add(u)
    if not edges:
        return "INVALID no edges"
    # 4-cycles: two distinct vertices with >= 2 common neighbours.
    # cn[u][v] = the unique common neighbour of u and v (or -1).
    cn = [[-1] * N for _ in range(N)]
    for w in range(N):
        nb = sorted(adj[w])
        for i in range(len(nb)):
            a = nb[i]
            for j in range(i + 1, len(nb)):
                b = nb[j]
                if cn[a][b] != -1:
                    return "INVALID 4-cycle %d-%d-%d-%d" % (a, cn[a][b], b, w)
                cn[a][b] = w
                cn[b][a] = w
    # 5-cycles a-b-y-w-x-a: edge ab, x common nbr of (w,a), y common nbr of (w,b).
    # Common neighbours are unique here because there is no 4-cycle.
    for (a, b) in edges:
        ca = cn[a]
        cb = cn[b]
        for w in range(N):
            if w == a or w == b:
                continue
            x = ca[w]
            if x == -1 or x == b:
                continue
            y = cb[w]
            if y == -1 or y == a or y == x:
                continue
            return "INVALID 5-cycle %d-%d-%d-%d-%d" % (a, b, y, w, x)
    return "SCORE %d" % len(edges)

if __name__ == '__main__':
    try:
        out = main()
    except Exception as e:
        out = "INVALID internal error while checking (%s)" % type(e).__name__
    print(out)
