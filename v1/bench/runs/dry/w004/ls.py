import sys, os, time, random

N = 23
V = N * N
HERE = os.path.dirname(os.path.abspath(__file__))
seed = int(sys.argv[1]); TL = float(sys.argv[2]); mode = sys.argv[3] if len(sys.argv) > 3 else 'rand'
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
    # self-check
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
if mode.startswith('mod'):
    p = mode.split(',')
    A, B, M = int(p[1]), int(p[2]), int(p[3])
    T = set(int(x) for x in p[4:])
    order.sort(key=lambda v: 0 if ((A * (v // N) + B * (v % N)) % M) in T else 1)
elif mode == 'file':
    cur = set()
    for ln in open(os.path.join(HERE, 'solution.txt')):
        t = ln.split()
        if t: cur.add(int(t[0]) * N + int(t[1]))
    order.sort(key=lambda v: 0 if v in cur else 1)
for v in order:
    if cnt[v] == 0: add(v)
print('init', size, 'setup time', time.process_time() - t0); sys.stdout.flush()

best = size
bestS = set(v for v in range(V) if inS[v])
save(bestS)
tabu = [0] * V
it = 0
last_imp = 0
rr = random.random; ri = random.randrange
STALL = 60000
while True:
    it += 1
    if (it & 1023) == 0 and time.process_time() - t0 > TL: break
    # pick candidate
    moved = False
    for _ in range(12):
        v = ri(V)
        if inS[v] or tabu[v] > it: continue
        c = cnt[v]
        if c == 1:
            for a, b in tri_of[v]:
                if inS[a] and inS[b]: break
            u = a if rr() < 0.5 else b
            rem(u); tabu[u] = it + 8 + ri(12)
            add(v)
            moved = True
            break
        elif c == 2 and rr() < 0.02:
            bl = [(a, b) for a, b in tri_of[v] if inS[a] and inS[b]]
            # common vertex?
            s0 = set(bl[0]); s1 = set(bl[1]); com = s0 & s1
            if com:
                u = com.pop(); rem(u); tabu[u] = it + 8 + ri(12); add(v); moved = True; break
            elif rr() < 0.1:
                for pr in bl:
                    u = pr[0] if rr() < 0.5 else pr[1]
                    if inS[u]: rem(u); tabu[u] = it + 8 + ri(12)
                add(v); moved = True; break
    while freed:
        w = freed.pop()
        if not inS[w] and cnt[w] == 0: add(w)
    if size > best:
        best = size; last_imp = it
        bestS = set(v for v in range(V) if inS[v])
        save(bestS)
        print('best', best, 'it', it, 't', round(time.process_time() - t0, 1)); sys.stdout.flush()
    elif it - last_imp > STALL:
        # perturb: force-add a few random vertices
        last_imp = it
        if rr() < 0.3:
            # restart from best
            for v in range(V):
                if inS[v] and v not in bestS: rem(v)
            for v in bestS:
                if not inS[v]:
                    add(v)
            freed.clear()
        for _ in range(4 + ri(6)):
            v = ri(V)
            if inS[v]: continue
            for a, b in tri_of[v]:
                if inS[a] and inS[b]:
                    rem(a if rr() < 0.5 else b)
            add(v)
        while freed:
            w = freed.pop()
            if not inS[w] and cnt[w] == 0: add(w)
print('final best', best, 'iters', it)
