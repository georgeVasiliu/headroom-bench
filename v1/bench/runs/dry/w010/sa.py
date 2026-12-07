import sys, time, random, os, math
N = 23
T = float(sys.argv[1]); seed = int(sys.argv[2]); TEMP = float(sys.argv[3])
D = os.path.dirname(os.path.abspath(__file__))
random.seed(seed)
t0 = time.process_time()
V = N * N
vt = [[] for _ in range(V)]
nt = 0
for qx in range(N):
    for qy in range(N):
        for px in range(qx % 3, N, 3):
            for py in range(qy % 3, N, 3):
                if px == qx and py == qy: continue
                rx = qx + (px - qx) // 3; ry = qy + (py - qy) // 3
                q = qx * N + qy; p = px * N + py; r = rx * N + ry
                i = nt; nt += 1
                vt[q].append((i, r, p)); vt[r].append((i, q, p)); vt[p].append((i, q, r))
cnt = [0] * nt
inS = [False] * V
def add(v):
    inS[v] = True
    for i, _, _ in vt[v]: cnt[i] += 1
def rem(v):
    inS[v] = False
    for i, _, _ in vt[v]: cnt[i] -= 1
tag = sys.argv[5] if len(sys.argv) > 5 else 'sa%d' % seed
def save():
    with open(os.path.join(D, 'best_%s.txt' % tag), 'w') as f:
        for v in range(V):
            if inS[v]: f.write('%d %d\n' % (v // N, v % N))
size = 0; best = 0
if len(sys.argv) > 4 and sys.argv[4] != '-':
    for ln in open(sys.argv[4]):
        t = ln.split()
        if t:
            add(int(t[0]) * N + int(t[1])); size += 1
    best = size
it = 0
rr = random.randrange; rnd = random.random
MAXR = 4
pen = [math.exp(-k / TEMP) for k in range(MAXR + 2)]
while True:
    it += 1
    if it & 4095 == 0 and time.process_time() - t0 > T: break
    v = rr(V)
    if inS[v]: continue
    bl = [(a, b) for i, a, b in vt[v] if cnt[i] == 2]
    if not bl:
        add(v); size += 1
        if size > best:
            best = size; save()
            print(best, it, round(time.process_time() - t0, 1), flush=True)
        continue
    # greedy cover
    R = []
    ok = True
    while bl:
        if len(R) >= MAXR: ok = False; break
        d = {}
        for a, b in bl:
            d[a] = d.get(a, 0) + 1; d[b] = d.get(b, 0) + 1
        m = max(d.values())
        c = [x for x in d if d[x] == m]
        x = c[rr(len(c))] if len(c) > 1 else c[0]
        R.append(x)
        bl = [(a, b) for a, b in bl if a != x and b != x]
    if not ok: continue
    k = len(R) - 1
    if k > 0 and rnd() >= pen[k]: continue
    for x in R: rem(x)
    add(v); size -= k
print('final', best, size, it)
