import sys, os, time, math, random
import numpy as np
from itertools import combinations

D = os.path.dirname(os.path.abspath(__file__))
SOL = os.path.join(D, 'solution.txt')
R, K = 31, 16
TL = float(sys.argv[1]); seed = int(sys.argv[2])
T0 = float(sys.argv[3]); T1 = float(sys.argv[4])
random.seed(seed); np.random.seed(seed)

triples = list(combinations(range(K), 3))
W = np.zeros((K, 105, K), dtype=np.int64)
off = np.zeros((K, 105), dtype=np.int64)
mult = np.zeros((K, 105), dtype=np.int64)
fill = [0] * K
for t, tr in enumerate(triples):
    for p, c in enumerate(tr):
        k = fill[c]; fill[c] += 1
        off[c, k] = 27 * t
        mult[c, k] = (9, 3, 1)[p]
        for q, c2 in enumerate(tr):
            if c2 != c:
                W[c, k, c2] = (9, 3, 1)[q]

def score_of(M):
    cnt = np.zeros(560 * 27, dtype=np.int64)
    for t, (i, j, l) in enumerate(triples):
        idx = 27 * t + 9 * M[:, i] + 3 * M[:, j] + M[:, l]
        np.add.at(cnt, idx, 1)
    return cnt, int(np.count_nonzero(cnt))

def load():
    try:
        M = np.array([[int(x) for x in ln.split()] for ln in open(SOL) if ln.split()], dtype=np.int64)
        if M.shape == (R, K):
            return M
    except Exception:
        pass
    return None

def save(M):
    with open(SOL + '.tmp', 'w') as f:
        for r in range(R):
            f.write(' '.join(str(int(x)) for x in M[r]) + '\n')
    os.replace(SOL + '.tmp', SOL)

disk = load()
disk_best = score_of(disk)[1] if disk is not None else -1
if len(sys.argv) > 5 and sys.argv[5] == 'cont' and disk is not None:
    M = disk.copy()
else:
    M = np.random.randint(0, 3, size=(R, K)).astype(np.int64)
cnt, cur = score_of(M)
best = cur; bestM = M.copy()
st = time.process_time()
it = 0; T = T0
rnd = random.random; rr = random.randrange
cnz = np.count_nonzero
lastsave = st
while True:
    if it % 2000 == 0:
        el = time.process_time() - st
        if el > TL:
            break
        T = T0 * (T1 / T0) ** (el / TL)
        if best > disk_best and el - (lastsave - st) > 5:
            save(bestM); disk_best = best; lastsave = time.process_time()
    it += 1
    r = rr(R); c = rr(K)
    row = M[r]
    a = int(row[c])
    b = (a + 1 + rr(2)) % 3
    base = W[c].dot(row) + off[c]
    mc = mult[c]
    io = base + mc * a
    in_ = base + mc * b
    d = cnz(cnt[in_] == 0) - cnz(cnt[io] == 1)
    if d >= 0 or rnd() < math.exp(d / T):
        cnt[io] -= 1
        cnt[in_] += 1
        row[c] = b
        cur += d
        if cur > best:
            best = cur; bestM = M.copy()
if best > disk_best:
    save(bestM)
print('iters', it, 'cur', cur, 'best', best, 'disk_best_before', disk_best, 'check', score_of(bestM)[1])
