import sys, os
from collections import Counter
D = os.path.dirname(os.path.abspath(__file__))
M = [list(map(int, l.split())) for l in open(os.path.join(D, sys.argv[1])) if l.strip()]
R, K = 31, 16
cols = [[M[r][c] for r in range(R)] for c in range(K)]
print('col value counts', [tuple(Counter(c)[v] for v in range(3)) for c in cols])
pc = Counter()
for i in range(K):
    for j in range(i + 1, K):
        cc = Counter((cols[i][r], cols[j][r]) for r in range(R))
        pc[tuple(sorted(cc.get((a, b), 0) for a in range(3) for b in range(3)))] += 1
print('pair profiles', pc.most_common(8))
tc = Counter()
for i in range(K):
    for j in range(i + 1, K):
        for l in range(j + 1, K):
            tc[len(set((cols[i][r], cols[j][r], cols[l][r]) for r in range(R)))] += 1
print('triple cover dist', sorted(tc.items()))
hd = Counter()
for a in range(R):
    for b in range(a + 1, R):
        hd[sum(x != y for x, y in zip(M[a], M[b]))] += 1
print('row hamming', sorted(hd.items()))
# per-row: min distance
print('row min dist', [min(sum(x != y for x, y in zip(M[a], M[b])) for b in range(R) if b != a) for a in range(R)])
# linearity test: is sum of two rows (mod 3) close to another row?
best = Counter()
for a in range(R):
    for b in range(a + 1, R):
        s = [(x + y) % 3 for x, y in zip(M[a], M[b])]
        d = [(2 * x + 2 * y) % 3 for x, y in zip(M[a], M[b])]
        best[min(sum(x != y for x, y in zip(d, M[c])) for c in range(R))] += 1
print('dist of -(a+b) to nearest row', sorted(best.items()))
