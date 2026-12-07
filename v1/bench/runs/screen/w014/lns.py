import sys, time, random, os
X, Y, Z = 7, 8, 9
N = X * Y * Z
HERE = os.path.dirname(os.path.abspath(__file__))
SOL = os.path.join(HERE, 'solution.txt')
TL = float(sys.argv[1]) if len(sys.argv) > 1 else 10.0
seed = int(sys.argv[2]) if len(sys.argv) > 2 else 1
CAP = int(sys.argv[3]) if len(sys.argv) > 3 else 300
LMAX = int(sys.argv[4]) if len(sys.argv) > 4 else 10
WORSE = float(sys.argv[5]) if len(sys.argv) > 5 else 0.0
random.seed(seed)
T0 = time.process_time()

def vid(x, y, z): return (x * Y + y) * Z + z
co = [(x, y, z) for x in range(X) for y in range(Y) for z in range(Z)]
nb = []
for (x, y, z) in co:
    nb.append([vid((x+1) % X, y, z), vid((x-1) % X, y, z), vid(x, (y+1) % Y, z),
               vid(x, (y-1) % Y, z), vid(x, y, (z+1) % Z), vid(x, y, (z-1) % Z)])
def cd(a, b, m):
    d = abs(a - b); return min(d, m - d)
DT = [[cd(a[0], b[0], X) + cd(a[1], b[1], Y) + cd(a[2], b[2], Z) for b in co] for a in co]

def valid(P):
    pos = {}
    for i, v in enumerate(P):
        if v in pos: return False
        pos[v] = i
    for i, v in enumerate(P):
        if i + 1 < len(P) and P[i+1] not in nb[v]: return False
        for w in set(nb[v]):
            j = pos.get(w)
            if j is not None and abs(j - i) != 1: return False
    return True

def load():
    try:
        P = [vid(*map(int, l.split())) for l in open(SOL) if l.strip()]
        return P if valid(P) else []
    except Exception:
        return []

def save(P):
    if not valid(P):
        print('INTERNAL INVALID'); return
    if len(P) <= len(load()): return
    with open(SOL + '.tmp', 'w') as f:
        for v in P: f.write('%d %d %d\n' % co[v])
    os.replace(SOL + '.tmp', SOL)

inp = [0] * N
cnt = [0] * N

def greedy():
    inp_ = [0] * N; cnt_ = [0] * N
    s = random.randrange(N)
    P = [s]; inp_[s] = 1
    for n in nb[s]: cnt_[n] += 1
    stuck = 0
    while stuck < 2:
        t = P[-1]
        best = None; bs = 99
        for u in nb[t]:
            if inp_[u] or cnt_[u] != 1: continue
            sc = 0
            for w in nb[u]:
                if not inp_[w] and cnt_[w] == 0: sc += 1
            sc += random.random()
            if sc < bs: bs = sc; best = u
        if best is None:
            P.reverse(); stuck += 1; continue
        stuck = 0
        P.append(best); inp_[best] = 1
        for n in nb[best]: cnt_[n] += 1
    return P

P = load()
if len(P) < 50:
    for _ in range(150):
        Q = greedy()
        if len(Q) > len(P): P = Q
    print('greedy', len(P))
for v in P:
    inp[v] = 1
    for n in nb[v]: cnt[n] += 1

nodes = 0
best = None
seg = []
maxlen = 0
Lcur = 0
Db = None

def rec(t):
    global nodes, best
    nodes += 1
    if nodes > CAP: return True
    ns = nb[t][:]
    random.shuffle(ns)
    d = len(seg)
    for u in ns:
        if inp[u]: continue
        c = cnt[u]
        if c == 1:
            if d + Db[u] > maxlen: continue
            inp[u] = 1
            for n in nb[u]: cnt[n] += 1
            seg.append(u)
            r = rec(u)
            seg.pop()
            inp[u] = 0
            for n in nb[u]: cnt[n] -= 1
            if r: return True
        elif c == 2 and Db[u] == 1:
            ln = d + 1
            if ln >= maxlen:
                best = seg + [u]; return True
            if ln >= Lmin and (best is None or ln > len(best)):
                best = seg + [u]
    return False

def rec_free(t):
    global nodes, best
    nodes += 1
    if nodes > CAP: return True
    d = len(seg)
    if best is None or d > len(best):
        best = seg[:]
        if d >= maxlen: return True
    ns = nb[t][:]
    random.shuffle(ns)
    for u in ns:
        if inp[u] or cnt[u] != 1: continue
        inp[u] = 1
        for n in nb[u]: cnt[n] += 1
        seg.append(u)
        r = rec_free(u)
        seg.pop()
        inp[u] = 0
        for n in nb[u]: cnt[n] -= 1
        if r: return True
    return False

bestP = P[:]
CAPB = CAP
W0 = WORSE if WORSE else 1e-9
W1 = float(sys.argv[6]) if len(sys.argv) > 6 else W0
it = 0; imp = 0
nextrep = 5.0
Lmin = 0
while True:
    it += 1
    if it % 64 == 0:
        el = time.process_time() - T0
        if el > TL: break
        WORSE = W0 * (W1 / W0) ** (el / TL)
        if len(P) < len(bestP) - 8:
            for v in P:
                inp[v] = 0
                for n in nb[v]: cnt[n] -= 1
            P = bestP[:]
            for v in P:
                inp[v] = 1
                for n in nb[v]: cnt[n] += 1
        if el > nextrep:
            nextrep += 5.0
            print('t=%.0f it=%d len=%d best=%d' % (el, it, len(P), len(bestP)), flush=True)
            save(bestP)
    m = len(P)
    if random.random() < 0.08:
        if random.random() < 0.5: P.reverse()
        k = random.randint(1, min(LMAX + 4, m - 2))
        old = P[m-k:]
        for v in old:
            inp[v] = 0
            for n in nb[v]: cnt[n] -= 1
        del P[m-k:]
        nodes = 0; best = None; seg = []; maxlen = k + 3; CAP = CAPB
        rec_free(P[-1])
        if best is None or len(best) < k: best = old
        for v in best:
            inp[v] = 1
            for n in nb[v]: cnt[n] += 1
        P.extend(best)
    else:
        if random.random() < 0.9: L = random.randint(1, LMAX); CAP = CAPB
        else: L = random.randint(LMAX + 1, 2 * LMAX + 2); CAP = 8 * CAPB
        if m < L + 3: continue
        i = random.randrange(0, m - L - 1)
        a = P[i]; b = P[i+L+1]
        old = P[i+1:i+L+1]
        for v in old:
            inp[v] = 0
            for n in nb[v]: cnt[n] -= 1
        nodes = 0; best = None; seg = []; maxlen = L + 2; Db = DT[b]
        Lmin = L
        if WORSE and L > 3 and random.random() < WORSE: Lmin = 0; maxlen = L - 2
        rec(a)
        if best is None: best = old
        for v in best:
            inp[v] = 1
            for n in nb[v]: cnt[n] += 1
        P[i+1:i+L+1] = best
    if len(P) > len(bestP):
        bestP = P[:]; imp += 1
save(bestP)
print('done it=%d len=%d best=%d' % (it, len(P), len(bestP)))
