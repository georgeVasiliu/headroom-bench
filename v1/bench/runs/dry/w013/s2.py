import sys, random, math, time, os
D = os.path.dirname(os.path.abspath(__file__))
T1 = float(sys.argv[1]); T2 = float(sys.argv[2]); seed = int(sys.argv[3])
random.seed(seed)
N = 77
t0 = time.process_time()

def save(edges, name):
    with open(os.path.join(D, name + '.tmp'), 'w') as f:
        for u, v in edges:
            f.write('%d %d\n' % (u, v))
    os.replace(os.path.join(D, name + '.tmp'), os.path.join(D, name))

def best_known():
    try:
        return int(open(os.path.join(D, 'best.txt')).read())
    except Exception:
        return 0

def canadd(adj, u, v):
    au = adj[u]; av = adj[v]
    if au >> v & 1: return False
    if au & av:
        pass  # triangle fine
    mu = au; nv = av & ~(1 << u)
    excl = ~((1 << u) | (1 << v))
    # length 3 paths
    x = au & ~(1 << v)
    nu_list = []
    while x:
        lb = x & -x; a = lb.bit_length() - 1; x ^= lb
        if adj[a] & nv & ~lb: return False
        nu_list.append(a)
    nv_list = []
    x = nv
    while x:
        lb = x & -x; nv_list.append(lb.bit_length() - 1); x ^= lb
    for a in nu_list:
        aa = adj[a] & excl
        for c in nv_list:
            if c != a and aa & adj[c]: return False
    return True

def greedy(adj, pairs):
    added = 0
    for u, v in pairs:
        if canadd(adj, u, v):
            adj[u] |= 1 << v; adj[v] |= 1 << u; added += 1
    return added

def edges_of(adj):
    return [(u, v) for u in range(N) for v in range(u + 1, N) if adj[u] >> v & 1]

start = sys.argv[4] if len(sys.argv) > 4 else None
if start:
    adj = [0] * N
    for ln in open(os.path.join(D, start)):
        t = ln.split()
        if t:
            u, v = int(t[0]), int(t[1]); adj[u] |= 1 << v; adj[v] |= 1 << u
else:
    q = int(sys.argv[5]); R = int(sys.argv[6])
    def gm(a, b):
        r = 0
        while b:
            if b & 1: r ^= a
            a <<= 1
            if a & 8: a ^= 11
            b >>= 1
        return r
    pts = []
    for a in range(q):
        for b in range(q):
            for c in range(q):
                t = (a, b, c)
                nz = [x for x in t if x]
                if nz and nz[0] == 1: pts.append(t)
    P = len(pts)
    M = 2 * P
    nb = [[] for _ in range(M)]
    for i, p in enumerate(pts):
        for j, l in enumerate(pts):
            if ((gm(p[0],l[0]) ^ gm(p[1],l[1]) ^ gm(p[2],l[2])) if q == 8 else (p[0]*l[0] + p[1]*l[1] + p[2]*l[2]) % q) == 0:
                nb[i].append(P + j); nb[P + j].append(i)
    nbs = [set(x) for x in nb]
    bestS = None; bestE = -1
    while time.process_time() - t0 < T1:
        ins = [False] * M
        S = random.sample(range(M), N)
        for v in S: ins[v] = True
        O = [v for v in range(M) if not ins[v]]
        dg = [sum(1 for w in nb[v] if ins[w]) for v in range(M)]
        E = sum(dg[v] for v in S) // 2
        T = 1.5
        it = 0
        tend = min(T1, time.process_time() - t0 + T1 / R)
        while True:
            it += 1
            if it % 2000 == 0:
                if time.process_time() - t0 > tend: break
                T = max(float(sys.argv[7]), T * 0.985)
            i = random.randrange(N); j = random.randrange(M - N)
            u = S[i]; v = O[j]
            d = dg[v] - dg[u] - (1 if v in nbs[u] else 0)
            if d >= 0 or random.random() < math.exp(d / T):
                S[i] = v; O[j] = u; ins[u] = False; ins[v] = True
                for w in nb[u]: dg[w] -= 1
                for w in nb[v]: dg[w] += 1
                E += d
                if E > bestE:
                    bestE = E; bestS = S[:]
        print('SA restart done, bestE', bestE, flush=True)
    idx = {v: i for i, v in enumerate(bestS)}
    adj = [0] * N
    for v in bestS:
        for w in nb[v]:
            if w in idx: adj[idx[v]] |= 1 << idx[w]
    save(edges_of(adj), 'base%d.txt' % q)

allpairs = [(u, v) for u in range(N) for v in range(u + 1, N)]
random.shuffle(allpairs)
greedy(adj, allpairs)
E = sum(bin(a).count('1') for a in adj) // 2
print('after greedy', E, flush=True)
best = E
if best > best_known():
    save(edges_of(adj), 'cand.txt'); open(os.path.join(D, 'best.txt'), 'w').write(str(best))
# perturbation search
it = 0
while time.process_time() - t0 < T1 + T2:
    it += 1
    old = adj[:]
    el = edges_of(adj)
    k = random.choice((1, 1, 2, 2, 3, 4, 6))
    if random.random() < 0.3:
        # remove edges around a vertex
        v = random.randrange(N)
        rem = [e for e in el if v in e]
        random.shuffle(rem); rem = rem[:k]
    else:
        rem = random.sample(el, k)
    for u, v in rem:
        adj[u] &= ~(1 << v); adj[v] &= ~(1 << u)
    random.shuffle(allpairs)
    remset = set(rem)
    greedy(adj, [p for p in allpairs if p not in remset])
    greedy(adj, rem)
    E2 = sum(bin(a).count('1') for a in adj) // 2
    if E2 >= E:
        if E2 > E: print('it', it, 'E', E2, flush=True)
        E = E2
        if E > best:
            best = E
            if best > best_known():
                save(edges_of(adj), 'cand.txt'); open(os.path.join(D, 'best.txt'), 'w').write(str(best))
    else:
        adj = old
print('final', E, 'best', best, 'iters', it)
