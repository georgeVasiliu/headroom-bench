import sys, random, time, os
D = (7, 8, 9)
N = 504
WD = os.path.dirname(os.path.abspath(__file__))
SOL = os.path.join(WD, 'solution.txt')

def idx(x, y, z): return (x * 8 + y) * 9 + z
def coords(v): return (v // 72, (v // 9) % 8, v % 9)
NB = []
NBM = []
for v in range(N):
    c = coords(v)
    l = []
    for k in range(3):
        for d in (1, -1):
            w = list(c); w[k] = (w[k] + d) % D[k]
            l.append(idx(*w))
    NB.append(l)
    m = 0
    for w in l: m |= 1 << w
    NBM.append(m)
BIT = [1 << v for v in range(N)]

def valid(P):
    pos = {v: i for i, v in enumerate(P)}
    if len(pos) != len(P): return False
    for i, v in enumerate(P):
        if i + 1 < len(P) and P[i + 1] not in NB[v]: return False
        for w in NB[v]:
            j = pos.get(w)
            if j is not None and abs(j - i) != 1: return False
    return True

def cur_best():
    try:
        return sum(1 for l in open(SOL) if l.strip())
    except Exception:
        return 0

def save(P):
    if len(P) > cur_best() and valid(P):
        with open(SOL, 'w') as f:
            for v in P: f.write('%d %d %d\n' % coords(v))
        print('saved', len(P), flush=True)

def beam(head, B, W, noise, rng, deadline):
    """Extend from head; B = blocked mask (includes head and everything forbidden).
    Returns list of new vertices (excluding head) of best extension, and all."""
    levels = []  # each: list of (parent, vertex)
    cur = [(head, B)]
    best = (0, 0)  # (level count, index)
    rnd = rng.random
    while cur:
        if time.time() > deadline: break
        cand = {}
        for pi, (h, b) in enumerate(cur):
            nbm = b | NBM[h]
            for w in NB[h]:
                if not (b >> w) & 1:
                    key = (w, nbm)
                    if key not in cand:
                        cand[key] = pi
        if not cand: break
        items = [(nbm.bit_count() + rnd() * noise, w, nbm, pi) for (w, nbm), pi in cand.items()]
        if len(items) > W:
            items.sort(key=lambda t: t[0])
            items = items[:W]
        levels.append([(pi, w) for _, w, _, pi in items])
        cur = [(w, nbm) for _, w, nbm, _ in items]
    # reconstruct from last level index 0 (any state at deepest level)
    path = []
    i = 0
    for lv in reversed(levels):
        pi, w = lv[i]
        path.append(w)
        i = pi
    path.reverse()
    return path

def full(W, noise, seed, deadline):
    rng = random.Random(seed)
    s = rng.randrange(N)
    ext = beam(s, BIT[s], W, noise, rng, deadline)
    P = [s] + ext
    save(P)
    # extend tail: blocked = occ | N(all vertices except start)
    B = 0
    for v in P: B |= BIT[v]
    for v in P[1:]: B |= NBM[v]
    ext2 = beam(s, B, W, noise, rng, deadline)
    P = ext2[::-1] + P
    save(P)
    return P

if __name__ == '__main__':
    W = int(sys.argv[1]); noise = float(sys.argv[2]); seed = int(sys.argv[3]); tl = float(sys.argv[4])
    t0 = time.time()
    deadline = t0 + tl
    k = 0
    while time.time() < deadline:
        t1 = time.time()
        P = full(W, noise, seed + k, deadline)
        print('run', k, 'len', len(P), 'time %.1f' % (time.time() - t1), flush=True)
        k += 1
        if time.time() + (time.time() - t1) > deadline: break
