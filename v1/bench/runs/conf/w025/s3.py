import sys, random, time, math, os
D = (7, 8, 9)
W = os.path.dirname(os.path.abspath(__file__))
seed = int(sys.argv[1]); TL = float(sys.argv[2])
init = sys.argv[3] if len(sys.argv) > 3 and sys.argv[3] != '-' else None
T0 = float(sys.argv[4]) if len(sys.argv) > 4 else 0.7
T = T0
T1 = float(sys.argv[10]) if len(sys.argv) > 10 else T0
MEAN = float(sys.argv[5]) if len(sys.argv) > 5 else 12.0
NOISE = float(sys.argv[6]) if len(sys.argv) > 6 else 0.8
PMID = float(sys.argv[7]) if len(sys.argv) > 7 else 0.1
KMAX = int(sys.argv[8]) if len(sys.argv) > 8 else 8
SHOW = int(sys.argv[9]) if len(sys.argv) > 9 else 0
random.seed(seed)
N = 504
def idx(x, y, z): return (x * 8 + y) * 9 + z
def co(v): return (v // 72, (v // 9) % 8, v % 9)
nb = []
for v in range(N):
    c = co(v); l = []
    for k in range(3):
        for d in (1, -1):
            w = list(c); w[k] = (w[k] + d) % D[k]; l.append(idx(*w))
    nb.append(l)
def cd(a, b, n):
    d = abs(a - b); return min(d, n - d)
C = [co(v) for v in range(N)]
dist = [[cd(C[a][0], C[b][0], 7) + cd(C[a][1], C[b][1], 8) + cd(C[a][2], C[b][2], 9) for b in range(N)] for a in range(N)]
cnt = [0] * N; inp = [False] * N; path = []
def push(w):
    inp[w] = True; path.append(w)
    for u in nb[w]: cnt[u] += 1
def pop():
    w = path.pop(); inp[w] = False
    for u in nb[w]: cnt[u] -= 1
    return w
def readsol(fn):
    return [idx(*map(int, l.split())) for l in open(fn) if l.strip()]
def save(p, fn):
    with open(fn, 'w') as f:
        for v in p: f.write('%d %d %d\n' % co(v))
if init:
    for v in readsol(os.path.join(W, init)): push(v)
else:
    push(random.randrange(N)); push(nb[path[0]][0])
solfile = os.path.join(W, 'solution.txt')
try: cur_best_file = len(readsol(solfile))
except Exception: cur_best_file = 0
rnd = random.random
def grow():
    e = path[-1]
    while True:
        best = None; bk = 1e9
        for w in nb[e]:
            if cnt[w] == 1 and not inp[w]:
                o = 0
                for u in nb[w]:
                    if cnt[u] == 0: o += 1
                k = (o if o > 0 else 9) + rnd() * NOISE
                if k < bk: bk = k; best = w
        if best is None: return
        inp[best] = True; path.append(best)
        for u in nb[best]: cnt[u] += 1
        e = best
budget = [0]
def dfs(cur, d, b, target, maxm, new):
    # d = number of interior vertices placed so far
    budget[0] -= 1
    if budget[0] < 0: return False
    db = dist[b]
    cands = nb[cur][:]
    random.shuffle(cands)
    for w in cands:
        if inp[w]: continue
        c = cnt[w]
        if c == 2 and db[w] == 1:
            if d + 1 >= target:
                new.append(w); inp[w] = True
                for u in nb[w]: cnt[u] += 1
                return True
        elif c == 1 and db[w] > 1 and db[w] - 1 <= maxm - (d + 1):
            new.append(w); inp[w] = True
            for u in nb[w]: cnt[u] += 1
            if dfs(w, d + 1, b, target, maxm, new): return True
            new.pop(); inp[w] = False
            for u in nb[w]: cnt[u] -= 1
            if budget[0] < 0: return False
    return False
def middle():
    global path
    L = len(path)
    k = random.randint(1, KMAX)
    if k > L - 2: return 0
    i = random.randrange(0, L - k - 1); j = i + k + 1
    a = path[i]; b = path[j]
    old = path[i + 1:j]
    r = rnd()
    target = k + (0 if r < 0.35 else 1 if r < 0.6 else 2 if r < 0.7 else -1 if r < 0.85 else -2 if r < 0.95 else -3)
    if target < k and rnd() > math.exp((target - k) / T): return 0
    if target < 1: return 0
    for w in old:
        inp[w] = False
        for u in nb[w]: cnt[u] -= 1
    new = []
    budget[0] = 300
    if dfs(a, 0, b, target, k + 2, new):
        path[i + 1:j] = new
        return len(new) - k
    for w in old:
        inp[w] = True
        for u in nb[w]: cnt[u] += 1
    return 0
grow()
best = list(path); bl = len(best)
t0 = time.process_time(); it = 0; lastp = t0; mg = 0; mc = 0; ms = 0
while True:
    it += 1
    if it & 255 == 0:
        now = time.process_time()
        if now - t0 > TL: break
        T = T0 * (T1 / T0) ** ((now - t0) / TL)
        if now - lastp > 10:
            lastp = now; print(it, len(path), bl, 'mid', mc, ms, mg, flush=True)
    if rnd() < PMID:
        mc += 1
        L0 = len(path)
        g = middle()
        if len(path) != L0 or g: ms += 1
        if g > 0: mg += g
        nl = len(path)
    else:
        if rnd() < 0.5: path.reverse()
        L = len(path)
        k = int(random.expovariate(1.0 / MEAN)) + 1
        if k > L - 2: k = L - 2
        saved = []
        for _ in range(k): saved.append(pop())
        grow()
        nl = len(path)
        if not (nl >= L or rnd() < math.exp((nl - L) / T)):
            while len(path) > L - k: pop()
            while saved: push(saved.pop())
            nl = L
    if nl > bl:
        bl = nl; best = list(path)
        if bl > cur_best_file:
            cur_best_file = bl; save(best, solfile)
save(best, os.path.join(W, 'best_%d.txt' % seed))
print('FINAL', bl, 'iters', it, 'mid', mc, ms, mg)
if SHOW:
    s = set(best)
    for x in range(7):
        print('   '.join(''.join('#' if idx(x, y, z) in s else '.' for y in range(8)) for z in range(9)))
    h = [0] * 7
    bs = set(best)
    for v in range(N):
        if v not in bs: h[sum(1 for u in nb[v] if u in bs)] += 1
    print('nonpath nbr-count hist', h)
    dirs = ''.join('xyz'[[k for k in range(3) if co(best[i])[k] != co(best[i + 1])[k]][0]] for i in range(len(best) - 1))
    print(dirs)
