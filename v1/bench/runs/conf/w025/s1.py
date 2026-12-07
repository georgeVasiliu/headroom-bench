import sys, random, time, math, os
D = (7, 8, 9)
W = os.path.dirname(os.path.abspath(__file__))
seed = int(sys.argv[1]); TL = float(sys.argv[2])
init = sys.argv[3] if len(sys.argv) > 3 else None
T = float(sys.argv[4]) if len(sys.argv) > 4 else 0.7
MEAN = float(sys.argv[5]) if len(sys.argv) > 5 else 12.0
NOISE = float(sys.argv[6]) if len(sys.argv) > 6 else 0.8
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
    for v in readsol(init): push(v)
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
grow()
best = list(path); bl = len(best)
t0 = time.process_time(); it = 0; lastp = t0
while True:
    it += 1
    if it & 255 == 0:
        now = time.process_time()
        if now - t0 > TL: break
        if now - lastp > 10:
            lastp = now; print(it, len(path), bl, flush=True)
    if rnd() < 0.5: path.reverse()
    L = len(path)
    k = int(random.expovariate(1.0 / MEAN)) + 1
    if k > L - 2: k = L - 2
    saved = []
    for _ in range(k): saved.append(pop())
    grow()
    nl = len(path)
    if nl >= L or rnd() < math.exp((nl - L) / T):
        if nl > bl:
            bl = nl; best = list(path)
            if bl > cur_best_file:
                cur_best_file = bl; save(best, solfile)
    else:
        while len(path) > L - k: pop()
        while saved: push(saved.pop())
save(best, os.path.join(W, 'best_%d.txt' % seed))
print('FINAL', bl, 'iters', it)
