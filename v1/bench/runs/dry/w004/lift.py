import sys, os, time, random
N = 23; GV = N * N; m = 7
HERE = os.path.dirname(os.path.abspath(__file__))
seed = int(sys.argv[1]); TL = float(sys.argv[2])
random.seed(seed)
t0 = time.process_time()
tri_of = [[] for _ in range(GV)]
for qx in range(N):
    for dx in range(-7, 8):
        if not (0 <= qx + 3 * dx < N): continue
        for qy in range(N):
            for dy in range(-7, 8):
                if dx == 0 and dy == 0: continue
                if not (0 <= qy + 3 * dy < N): continue
                a = qx * N + qy; b = (qx + dx) * N + qy + dy; c = (qx + 3 * dx) * N + qy + 3 * dy
                tri_of[a].append((b, c)); tri_of[b].append((a, c)); tri_of[c].append((a, b))
Ts = []
for fn in ('T_7.txt', 'T_7_7.txt'):
    p = os.path.join(HERE, fn)
    if os.path.exists(p):
        for ln in open(p):
            s = frozenset(map(int, ln.split()))
            if len(s) == 13 and s not in Ts: Ts.append(s)
print('base T sets', len(Ts))
allv = list(range(GV))
def greedy(first):
    g = [0] * GV; gc = [0] * GV; out = []
    random.shuffle(first); random.shuffle(allv)
    for v in first + allv:
        if g[v] or gc[v]: continue
        g[v] = 1; out.append(v)
        for a, b in tri_of[v]:
            if g[a]: gc[b] += 1
            if g[b]: gc[a] += 1
    return out
def gbest():
    try: return int(open(os.path.join(HERE, 'best_count.txt')).read().strip())
    except Exception: return 9
gb = 0; hist = {}
tops = []
n = 0
while time.process_time() - t0 < TL:
    s = Ts[random.randrange(len(Ts))]
    while True:
        a, b, c, d = [random.randrange(7) for _ in range(4)]
        if (a * d - b * c) % 7: break
    s2 = set((((a * (t // 7) + b * (t % 7)) % 7), ((c * (t // 7) + d * (t % 7)) % 7)) for t in s)
    for sx in range(7):
        for sy in range(7):
            first = [x * N + y for x in range(N) for y in range(N) if ((x + sx) % 7, (y + sy) % 7) in s2]
            for _ in range(2):
                o = greedy(first); n += 1
                L = len(o); hist[L] = hist.get(L, 0) + 1
                if L >= gb:
                    if L > gb:
                        gb = L; print('lift best', gb, 'n', n, 't', round(time.process_time() - t0, 1)); sys.stdout.flush()
                        S = set(o)
                        for v in S:
                            for p, q in tri_of[v]:
                                assert not (p in S and q in S)
                        if gb > gbest():
                            with open(os.path.join(HERE, 'solution.txt'), 'w') as f:
                                for v in sorted(S): f.write('%d %d\n' % (v // N, v % N))
                            with open(os.path.join(HERE, 'best_count.txt'), 'w') as f: f.write('%d\n' % gb)
print('greedies', n, 'hist', sorted(hist.items()))
