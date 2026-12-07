import os, math
D = os.path.dirname(os.path.abspath(__file__))
PR = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]
def cost(A):
    s = set(); p = set()
    for i in range(len(A)):
        for j in range(i, len(A)):
            s.add(A[i] + A[j]); p.add(A[i] * A[j])
    return len(s), len(p)
M = 40000
lp = [0] * (M + 1)  # largest prime factor
for i in range(2, M + 1):
    if lp[i] == 0:
        for j in range(i, M + 1, i): lp[j] = i
lp[1] = 1
best = (10**9, None)
for P in PR[2:]:
    sm = [n for n in range(1, M + 1) if lp[n] <= P]
    row = []
    for N in (1, 10, 30, 60, 100, 200, 400, 1000, 3000, 10000):
        A = [n for n in sm if n >= N][:100]
        if len(A) < 100: continue
        s, p = cost(A)
        row.append('%d:%d+%d=%d' % (N, s, p, s + p))
        if s + p < best[0]: best = (s + p, A, P, N)
    print(P, ' '.join(row))
print('best', best[0], best[2], best[3])
open(os.path.join(D, 'grid_best.txt'), 'w').write('\n'.join(map(str, best[1])) + '\n')
s, p = cost([int(x) for x in open(os.path.join(D, 'best_1.txt')).read().split()])
print('sa best split', s, p)
