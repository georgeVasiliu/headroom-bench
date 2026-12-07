import sys, os, itertools, collections
W = os.path.dirname(os.path.abspath(__file__))
for fn in sys.argv[1:]:
    M = [list(map(int, l.split())) for l in open(os.path.join(W, fn)) if l.strip()]
    h = collections.Counter()
    percol = [0]*16
    for i, j, l in itertools.combinations(range(16), 3):
        n = len(set((r[i], r[j], r[l]) for r in M))
        h[n] += 1
        for c in (i, j, l): percol[c] += 27 - n
    print(fn, sorted(h.items()))
    print(' loss per col', percol)
    # column balance and pair coverage
    print(' col counts', [tuple(sum(1 for r in M if r[c] == v) for v in range(3)) for c in range(16)])
    pc = collections.Counter()
    for i, j in itertools.combinations(range(16), 2):
        cc = collections.Counter((r[i], r[j]) for r in M)
        pc[(min(cc.values()) if len(cc) == 9 else 0, max(cc.values()))] += 1
    print(' pair (min,max) mult', sorted(pc.items()))
    print(' distinct rows', len(set(map(tuple, M))))
    # hamming distance distribution between rows
    hd = collections.Counter(sum(a != b for a, b in zip(r1, r2)) for r1, r2 in itertools.combinations(M, 2))
    print(' row dist', sorted(hd.items()))
