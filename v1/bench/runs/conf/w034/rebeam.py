import sys, random, time
from beam import N, NB, NBM, BIT, coords, idx, valid, SOL, save
from beam2 import beam

def load(fn):
    return [idx(*map(int, l.split())) for l in open(fn) if l.strip()]

tl = float(sys.argv[1]); seed = int(sys.argv[2]); W = int(sys.argv[3]); fmin = float(sys.argv[4])
rng = random.Random(seed)
P = load(SOL)
deadline = time.process_time() + tl
it = 0; eq = 0; imp = 0
while time.process_time() < deadline:
    it += 1
    if rng.random() < 0.5: P.reverse()
    n = len(P)
    k = rng.randint(int(fmin * n), n - 8)
    pre = P[:k + 1]
    B = 0
    for v in pre: B |= BIT[v]
    for v in pre[:-1]: B |= NBM[v]
    pen = (0.0, 1.0, 1.0) if rng.random() < 0.6 else (0.0, 0.0, 0.0)
    ext = beam(pre[-1], B, W, rng.choice((0.5, 1.0, 2.0)), rng, deadline, pen)
    Q = pre + ext
    if len(Q) >= n:
        if len(Q) > n:
            imp += 1; save(Q)
        else: eq += 1
        P = Q
print('iters', it, 'eq', eq, 'imp', imp, 'len', len(P))
