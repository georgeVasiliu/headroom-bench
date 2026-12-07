# generates verify.py for the 8 tasks from a shared hardened header
import os
T = '/tmp/claude-0/-home-claude/bb672557-fb64-58ac-b3c8-b7ea8badf962/scratchpad/bench/tasks'
HEAD = '''#!/usr/bin/env python3
"""%(doc)s
Exact integer arithmetic. Usage: python3 verify.py <solution_file>"""
import sys, os, re

MAX_BYTES = 200000
%(consts)s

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
    for i, ln in enumerate(text.split('\\n')):
        t = ln.split()
        if t:
            rows.append((i + 1, t))
    return rows, None

def main():
    rows, err = read_rows(sys.argv)
    if err:
        return err
%(body)s

if __name__ == '__main__':
    try:
        out = main()
    except Exception as e:
        out = "INVALID internal error while checking (%%s)" %% type(e).__name__
    print(out)
'''
tasks = {}

tasks['sumprod'] = dict(doc="Verifier for sumprod: 100 distinct positive integers, minimise |A+A| + |A*A|.",
consts="N = 100\nLIMIT = 10 ** 9\nTOK = re.compile(r'[0-9]{1,10}\\Z')",
body='''    if len(rows) != N:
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
    return "SCORE %d" % (N * (N + 1) - len(sums) - len(prods))''')

tasks['intercal'] = dict(doc="Verifier for intercal: Latin square of order 20, maximise the number of intercalates.",
consts="N = 20\nTOK = re.compile(r'[0-9]{1,3}\\Z')",
body='''    if len(rows) != N:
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
    return "SCORE %d" % cnt''')

tasks['snake'] = dict(doc="Verifier for snake: longest induced path in the torus grid graph Z_7 x Z_8 x Z_9.",
consts="DIMS = (7, 8, 9)\nTOK = re.compile(r'[0-9]{1,3}\\Z')",
body='''    nv = DIMS[0] * DIMS[1] * DIMS[2]
    P = []
    for ln, t in rows:
        if len(t) != 3:
            return "INVALID line %d: expected 3 tokens" % ln
        v = []
        for k in range(3):
            if not TOK.match(t[k]):
                return "INVALID line %d: bad integer token" % ln
            x = int(t[k])
            if not (0 <= x < DIMS[k]):
                return "INVALID line %d: coordinate out of range" % ln
            v.append(x)
        P.append(tuple(v))
        if len(P) > nv:
            return "INVALID too many vertices"
    if not P:
        return "INVALID no vertices"
    pos = {}
    for i, v in enumerate(P):
        if v in pos:
            return "INVALID vertex repeated (entries %d and %d)" % (pos[v] + 1, i + 1)
        pos[v] = i
    def nbrs(v):
        out = set()
        for k in range(3):
            for d in (1, -1):
                w = list(v)
                w[k] = (w[k] + d) % DIMS[k]
                out.add(tuple(w))
        return out
    for i, v in enumerate(P):
        nb = nbrs(v)
        if i + 1 < len(P) and P[i + 1] not in nb:
            return "INVALID entries %d and %d are not adjacent" % (i + 1, i + 2)
        for w in nb:
            j = pos.get(w)
            if j is not None and abs(j - i) != 1:
                return "INVALID chord: entries %d and %d are adjacent in the graph" % (min(i, j) + 1, max(i, j) + 1)
    return "SCORE %d" % len(P)''')

tasks['sqpack'] = dict(doc="Verifier for sqpack: pack squares of pairwise distinct integer sides (sides 1..22) into a 45 x 45 square, maximise covered area.",
consts="N = 45\nSMAX = 22\nTOK = re.compile(r'[0-9]{1,3}\\Z')",
body='''    sq = []
    for ln, t in rows:
        if len(t) != 3:
            return "INVALID line %d: expected 3 tokens" % ln
        for s in t:
            if not TOK.match(s):
                return "INVALID line %d: bad integer token" % ln
        x, y, s = int(t[0]), int(t[1]), int(t[2])
        if s < 1 or s > SMAX:
            return "INVALID line %d: side must be between 1 and %d" % (ln, SMAX)
        if x + s > N or y + s > N:
            return "INVALID line %d: square sticks out of the board" % ln
        sq.append((x, y, s, ln))
        if len(sq) > SMAX:
            return "INVALID too many squares"
    if not sq:
        return "INVALID no squares"
    if len(set(q[2] for q in sq)) != len(sq):
        return "INVALID two squares have the same side length"
    for i in range(len(sq)):
        x1, y1, s1, l1 = sq[i]
        for j in range(i + 1, len(sq)):
            x2, y2, s2, l2 = sq[j]
            if x1 < x2 + s2 and x2 < x1 + s1 and y1 < y2 + s2 and y2 < y1 + s1:
                return "INVALID squares on lines %d and %d overlap" % (l1, l2)
    return "SCORE %d" % sum(q[2] * q[2] for q in sq)''')

tasks['tricover'] = dict(doc="Verifier for tricover: 31 x 16 array over {0,1,2}, maximise the number of covered (column triple, value triple) combinations.",
consts="R = 31\nK = 16",
body='''    if len(rows) != R:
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
    return "SCORE %d" % total''')

tasks['acorr'] = dict(doc="Verifier for acorr: binary sequence of length 178, minimise the sum of squared aperiodic autocorrelations.",
consts="N = 178\nSCALE = 10 ** 6",
body='''    s = ''.join(''.join(t) for ln, t in rows)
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
    return "SCORE %d" % ((SCALE * N * N) // (2 * E))''')

tasks['patcount'] = dict(doc="Verifier for patcount: permutation of length 22, maximise the number of distinct order patterns of length 8 it contains.",
consts="N = 22\nK = 8\nTOK = re.compile(r'[0-9]{1,3}\\Z')",
body='''    from itertools import combinations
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
    return "SCORE %d" % len(seen)''')

tasks['dvec'] = dict(doc="Verifier for dvec: permutation of length 33, maximise the number of distinct displacement vectors.",
consts="N = 33\nTOK = re.compile(r'[0-9]{1,3}\\Z')",
body='''    toks = [s for ln, t in rows for s in t]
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
    return "SCORE %d" % len(vecs)''')

tasks['apdisc'] = dict(doc="Verifier for apdisc: +-1 sequence of length 650, minimise the sum of squared partial sums along all homogeneous arithmetic progressions.",
consts="N = 650\nSCALE = 10 ** 9",
body='''    s = ''.join(''.join(t) for ln, t in rows)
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
    return "SCORE %d" % (SCALE // E)''')

tasks['polypack'] = dict(doc="Verifier for polypack: pack copies of a fixed heptomino (rotations and reflections allowed) into a 47 x 47 board.",
consts="N = 47\nPIECE = ((0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (2, 0), (2, 1))\nTOK = re.compile(r'[0-9]{1,3}\\Z')",
body='''    def norm(cells):
        mx = min(c[0] for c in cells)
        my = min(c[1] for c in cells)
        return tuple(sorted((c[0] - mx, c[1] - my) for c in cells))
    shapes = set()
    cur = list(PIECE)
    for _ in range(4):
        cur = [(y, -x) for (x, y) in cur]
        shapes.add(norm(cur))
        shapes.add(norm([(-x, y) for (x, y) in cur]))
    if len(rows) > (N * N) // len(PIECE):
        return "INVALID too many pieces"
    if not rows:
        return "INVALID no pieces"
    used = set()
    for ln, t in rows:
        if len(t) != 2 * len(PIECE):
            return "INVALID line %d: expected %d tokens" % (ln, 2 * len(PIECE))
        for s in t:
            if not TOK.match(s):
                return "INVALID line %d: bad integer token" % ln
        v = [int(s) for s in t]
        cells = [(v[2 * i], v[2 * i + 1]) for i in range(len(PIECE))]
        for (x, y) in cells:
            if not (0 <= x < N and 0 <= y < N):
                return "INVALID line %d: cell outside the board" % ln
        if len(set(cells)) != len(PIECE):
            return "INVALID line %d: repeated cell within a piece" % ln
        if norm(cells) not in shapes:
            return "INVALID line %d: cells do not form a copy of the piece" % ln
        for c in cells:
            if c in used:
                return "INVALID line %d: cell (%d,%d) already covered by an earlier piece" % (ln, c[0], c[1])
            used.add(c)
    return "SCORE %d" % len(rows)''')

for name, d in tasks.items():
    if name in ('sqpack','patcount'): continue
    os.makedirs(os.path.join(T, name), exist_ok=True)
    os.makedirs(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', name), exist_ok=True)
    with open(os.path.join(T, name, 'verify.py'), 'w') as f:
        f.write(HEAD % d)
print('ok')
