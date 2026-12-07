import sys, itertools, collections
for fn in sys.argv[1:]:
    M = [list(map(int, l.split())) for l in open(fn) if l.strip()]
    R, K = len(M), len(M[0])
    cols = [[M[r][c] for r in range(R)] for c in range(K)]
    h = collections.Counter()
    for i, j, l in itertools.combinations(range(K), 3):
        h[len(set(zip(cols[i], cols[j], cols[l])))] += 1
    print(fn, 'triple cov hist', sorted(h.items()))
    print(' col value counts', [tuple(c.count(v) for v in range(3)) for c in cols])
    ph = collections.Counter()
    for i, j in itertools.combinations(range(K), 2):
        cc = collections.Counter(zip(cols[i], cols[j]))
        ph[tuple(sorted(cc.values()))] += 1
    print(' pair count profiles', ph.most_common(8))
    dh = collections.Counter()
    for a, b in itertools.combinations(range(R), 2):
        dh[sum(x != y for x, y in zip(M[a], M[b]))] += 1
    print(' row hamming dist hist', sorted(dh.items()))
    # per-row: number of agreements pattern; rows uniquely-covering counts
    cnt = collections.Counter()
    for i, j, l in itertools.combinations(range(K), 3):
        for r in range(R):
            cnt[(i, j, l, M[r][i], M[r][j], M[r][l])] += 1
    uniq = []
    for r in range(R):
        u = sum(1 for i, j, l in itertools.combinations(range(K), 3) if cnt[(i, j, l, M[r][i], M[r][j], M[r][l])] == 1)
        uniq.append(u)
    print(' per-row unique covers', uniq)
    # agreement >=? pairs
    close = [(a, b, sum(x == y for x, y in zip(M[a], M[b]))) for a, b in itertools.combinations(range(R), 2)]
    print(' max agreements', sorted(close, key=lambda t: -t[2])[:6])
