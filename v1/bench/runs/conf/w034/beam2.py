import sys, random, time, os
from beam import N, NB, NBM, BIT, coords, idx, valid, SOL, WD, save
AXS = (0, 0, 1, 1, 2, 2)

def beam(head, B, W, noise, rng, deadline, pen):
    levels = []
    cur = [(head, B, 0.0)]
    rnd = rng.random
    while cur:
        if time.process_time() > deadline: break
        cand = {}
        for pi, (h, b, p) in enumerate(cur):
            nbm = b | NBM[h]
            nb = NB[h]
            for k in range(6):
                w = nb[k]
                if not (b >> w) & 1:
                    key = (w, nbm)
                    q = p + pen[AXS[k]]
                    o = cand.get(key)
                    if o is None or o[1] > q:
                        cand[key] = (pi, q)
        if not cand: break
        items = [(nbm.bit_count() + q + rnd() * noise, w, nbm, pi, q) for (w, nbm), (pi, q) in cand.items()]
        if len(items) > W:
            items.sort(key=lambda t: t[0])
            items = items[:W]
        levels.append([(t[3], t[1]) for t in items])
        cur = [(t[1], t[2], t[4]) for t in items]
    path = []
    i = 0
    for lv in reversed(levels):
        pi, w = lv[i]
        path.append(w)
        i = pi
    path.reverse()
    return path

def full(W, noise, seed, deadline, pen):
    rng = random.Random(seed)
    s = rng.randrange(N)
    P = [s] + beam(s, BIT[s], W, noise, rng, deadline, pen)
    B = 0
    for v in P: B |= BIT[v]
    for v in P[1:]: B |= NBM[v]
    P = beam(s, B, W, noise, rng, deadline, pen)[::-1] + P
    save(P)
    return P

if __name__ == '__main__':
    W = int(sys.argv[1]); noise = float(sys.argv[2]); seed = int(sys.argv[3]); tl = float(sys.argv[4])
    pen = tuple(float(a) for a in sys.argv[5:8])
    deadline = time.process_time() + tl
    k = 0; res = []
    while time.process_time() < deadline:
        P = full(W, noise, seed + k, deadline, pen)
        res.append(len(P)); k += 1
    print(W, noise, pen, 'runs', len(res), 'max', max(res), 'mean %.1f' % (sum(res[:-1]) / max(1, len(res) - 1)), flush=True)
