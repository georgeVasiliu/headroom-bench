import sys, os, time, random, math

N = 23
V = N * N
HERE = os.path.dirname(os.path.abspath(__file__))
seed = int(sys.argv[1]); TL = float(sys.argv[2]); T0 = float(sys.argv[3]); T1 = float(sys.argv[4])
mode = sys.argv[5] if len(sys.argv) > 5 else 'rand'
random.seed(seed)
t0 = time.process_time()

tri_of = [[] for _ in range(V)]
for qx in range(N):
    for dx in range(-7, 8):
        if not (0 <= qx + 3 * dx < N): continue
        for qy in range(N):
            for dy in range(-7, 8):
                if dx == 0 and dy == 0: continue
                if not (0 <= qy + 3 * dy < N): continue
                a = qx * N + qy; b = (qx + dx) * N + qy + dy; c = (qx + 3 * dx) * N + qy + 3 * dy
                tri_of[a].append((b, c)); tri_of[b].append((a, c)); tri_of[c].append((a, b))

inS = [0] * V
cnt = [0] * V
size = 0

def add(v):
    global size
    inS[v] = 1; size += 1
    for a, b in tri_of[v]:
        if inS[a]: cnt[b] += 1
        if inS[b]: cnt[a] += 1

freed = []
def rem(u):
    global size
    inS[u] = 0; size -= 1
    for a, b in tri_of[u]:
        if inS[a]:
            cnt[b] -= 1
            if cnt[b] == 0: freed.append(b)
        if inS[b]:
            cnt[a] -= 1
            if cnt[a] == 0: freed.append(a)

def gbest():
    try:
        return int(open(os.path.join(HERE, 'best_count.txt')).read().strip())
    except Exception:
        return 9

def save(S):
    for v in S:
        for a, b in tri_of[v]:
            assert not (a in S and b in S)
    if len(S) > gbest():
        with open(os.path.join(HERE, 'solution.txt'), 'w') as f:
            for v in sorted(S):
                f.write('%d %d\n' % (v // N, v % N))
        with open(os.path.join(HERE, 'best_count.txt'), 'w') as f:
            f.write('%d\n' % len(S))

order = list(range(V)); random.shuffle(order)
if mode == 'file':
    cur = set()
    for ln in open(os.path.join(HERE, sys.argv[6])):
        t = ln.split()
        if t: cur.add(int(t[0]) * N + int(t[1]))
    order.sort(key=lambda v: 0 if v in cur else 1)
for v in order:
    if cnt[v] == 0: add(v)
print('init', size); sys.stdout.flush()

best = size
save(set(v for v in range(V) if inS[v]))
it = 0
rr = random.random; ri = random.randrange
T = T0
pacc = [1.0, 1.0] + [math.exp(-(k - 1) / T) for k in range(2, 14)]
unsaved = False
while True:
    it += 1
    if (it & 4095) == 0:
        el = time.process_time() - t0
        if el > TL: break
        fr = el / TL
        T = T0 * (T1 / T0) ** fr
        pacc = [1.0, 1.0] + [math.exp(-(k - 1) / T) for k in range(2, 14)]
        if (it & 0xFFFFF) == 0:
            print('it', it, 't', round(el, 1), 'T', round(T, 3), 'size', size, 'best', best); sys.stdout.flush()
    v = ri(V)
    if inS[v]: continue
    c = cnt[v]
    if c == 0:
        add(v)
    elif c == 1:
        for a, b in tri_of[v]:
            if inS[a] and inS[b]: break
        rem(a if rr() < 0.5 else b)
        add(v)
    elif c <= 9:
        if rr() >= pacc[c] * 8: continue   # cheap prefilter (cover may be smaller than c)
        bl = [(a, b) for a, b in tri_of[v] if inS[a] and inS[b]]
        # greedy cover: most frequent vertex first
        f = {}
        for a, b in bl:
            f[a] = f.get(a, 0) + 1; f[b] = f.get(b, 0) + 1
        cover = []
        while bl:
            m = max(f.values())
            cand = [x for x in f if f[x] == m]
            u = cand[ri(len(cand))]
            cover.append(u)
            nb = []
            for a, b in bl:
                if a == u or b == u:
                    f[a] -= 1; f[b] -= 1
                else:
                    nb.append((a, b))
            bl = nb
        k = len(cover)
        if rr() < pacc[k]:
            for u in cover: rem(u)
            add(v)
    else:
        continue
    while freed:
        w = freed.pop()
        if not inS[w] and cnt[w] == 0: add(w)
    if size > best:
        best = size
        save(set(v for v in range(V) if inS[v]))
        print('best', best, 'it', it, 't', round(time.process_time() - t0, 1), 'T', round(T, 3)); sys.stdout.flush()
print('final best', best, 'iters', it)
