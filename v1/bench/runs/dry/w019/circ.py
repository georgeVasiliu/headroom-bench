import numpy as np, sys, time
t0 = time.process_time()

def circ_best(n, keep=5):
    m = n - 1
    tot = 1 << m
    best = []
    ch = 1 << 17
    sh = np.arange(m)
    for s in range(0, tot, ch):
        idx = np.arange(s, min(tot, s + ch), dtype=np.int64)
        C = np.zeros((len(idx), n))
        C[:, 1:] = 1 - 2 * ((idx[:, None] >> sh) & 1)
        F = np.fft.rfft(C, axis=1)
        d = np.abs(F[:, 0].real) * np.prod(np.abs(F[:, 1:]) ** 2, axis=1)
        k = np.argsort(d)[-keep:]
        for q in k:
            best.append((d[q], int(idx[q])))
        best = sorted(best)[-keep:]
    return best

def mat(n, code):
    c = [0] + [1 - 2 * ((code >> j) & 1) for j in range(n - 1)]
    return [[c[(j - i) % n] for j in range(n)] for i in range(n)]

for n in (7, 11, 15):
    b = circ_best(n)
    bound = (n - 2) ** ((n - 1) / 2) * (2 * n - 2) ** 0.5
    print(n, 'circ best', b[-1][0], 'bound', bound, 'ratio', b[-1][0] / bound, flush=True)
n = 23
b = circ_best(n, keep=8)
bound = (n - 2) ** ((n - 1) / 2) * (2 * n - 2) ** 0.5
for d, c in b:
    print(d, c, d / bound)
M = mat(n, b[-1][1])
print('check', abs(np.linalg.det(np.array(M, float))))
with open(sys.path[0] + '/cand_circ.txt', 'w') as f:
    for r in M:
        f.write(' '.join(map(str, r)) + '\n')
print('cpu', time.process_time() - t0)
