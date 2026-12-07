import sys, time, random, os
N = 23
T = float(sys.argv[1]); seed = int(sys.argv[2])
D = os.path.dirname(os.path.abspath(__file__))
random.seed(seed)
t0 = time.process_time()
V = N * N
tri = []            # list of (a,b,c)
vt = [[] for _ in range(V)]
for qx in range(N):
    for qy in range(N):
        for px in range(qx % 3, N, 3):
            for py in range(qy % 3, N, 3):
                if px == qx and py == qy: continue
                rx = qx + (px - qx) // 3; ry = qy + (py - qy) // 3
                q = qx * N + qy; p = px * N + py; r = rx * N + ry
                i = len(tri); tri.append((q, r, p))
                vt[q].append((i, r, p)); vt[r].append((i, q, p)); vt[p].append((i, q, r))
cnt = [0] * len(tri)
inS = [False] * V
S = []
def add(v):
    inS[v] = True
    for i, _, _ in vt[v]: cnt[i] += 1
def rem(v):
    inS[v] = False
    for i, _, _ in vt[v]: cnt[i] -= 1
def save(pts):
    with open(os.path.join(D, 'best_%d.txt' % seed), 'w') as f:
        for v in pts: f.write('%d %d\n' % (v // N, v % N))
size = 0; best = 0
if len(sys.argv) > 3:
    for ln in open(sys.argv[3]):
        t = ln.split()
        if t:
            add(int(t[0]) * N + int(t[1])); size += 1
    best = size
last = [-10**9] * V
it = 0
rr = random.randrange; rnd = random.random
TABU = 12
while True:
    it += 1
    if it & 4095 == 0 and time.process_time() - t0 > T: break
    v = rr(V)
    if inS[v]: continue
    u = -1; ok = True
    for i, a, b in vt[v]:
        if cnt[i] == 2:
            if u < 0:
                u = a; w = b
            elif u == -2:
                if a != w and b != w: ok = False; break
            else:
                # candidates u,w
                cu = (a == u or b == u); cw = (a == w or b == w)
                if cu and cw: pass
                elif cu: w = u; u = -2
                elif cw: u = -2
                else: ok = False; break
    if not ok: continue
    if u == -1:
        add(v); size += 1; last[v] = it
        if size > best:
            best = size; save([x for x in range(V) if inS[x]])
            print(best, it, round(time.process_time() - t0, 1), flush=True)
        continue
    if u == -2: x = w
    else: x = u if rnd() < 0.5 else w
    if it - last[v] < TABU: continue
    rem(x); add(v); last[x] = it; last[v] = it
print('final', best, it)
