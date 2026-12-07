import os
import numpy as np
W = os.path.dirname(os.path.abspath(__file__))
N = 178
def E(a):
    c = np.correlate(a, a, 'full')[N:]
    return int((c * c).sum())
res = []
for p in [149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199]:
    qr = set((x * x) % p for x in range(1, p))
    for z in (1, -1):
        leg = np.array([z if i == 0 else (1 if i in qr else -1) for i in range(p)], dtype=np.int64)
        for r in range(p):
            a = np.array([leg[(r + i) % p] for i in range(N)], dtype=np.int64)
            res.append((E(a), p, z, r, a))
res.sort(key=lambda t: t[0])
seen = 0
for j, (e, p, z, r, a) in enumerate(res[:8]):
    print(e, N * N / 2 / e, p, z, r)
for j in range(4):
    a = res[j * 2][4]
    open(os.path.join(W, 'candL%d.txt' % j), 'w').write(''.join('+' if x == 1 else '-' for x in a) + '\n')
