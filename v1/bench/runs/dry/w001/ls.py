import sys, random, time
# usage: ls.py W H seconds seed outfile [initfile]
W = int(sys.argv[1]); H = int(sys.argv[2]); TL = float(sys.argv[3]); seed = int(sys.argv[4])
out = sys.argv[5]
init = sys.argv[6] if len(sys.argv) > 6 else None
random.seed(seed)
t0 = time.process_time()
n = W * H
idx = lambda x, y: x * H + y
pairs = [[] for _ in range(n)]
for x in range(W):
    for y in range(H):
        for dx in range(-(W // 3) - 1, W // 3 + 2):
            for dy in range(-(H // 3) - 1, H // 3 + 2):
                if dx == 0 and dy == 0: continue
                x1, y1, x3, y3 = x + dx, y + dy, x + 3 * dx, y + 3 * dy
                if 0 <= x1 < W and 0 <= y1 < H and 0 <= x3 < W and 0 <= y3 < H:
                    a, b, c = idx(x, y), idx(x1, y1), idx(x3, y3)
                    pairs[a].append((b, c)); pairs[b].append((a, c)); pairs[c].append((a, b))
inS = [False] * n
cnt = [0] * n
size = 0
def add(u):
    global size
    inS[u] = True; size += 1
    for a, b in pairs[u]:
        if inS[a]: cnt[b] += 1
        if inS[b]: cnt[a] += 1
def rem(u):
    global size
    inS[u] = False; size -= 1
    for a, b in pairs[u]:
        if inS[a]: cnt[b] -= 1
        if inS[b]: cnt[a] -= 1
if init:
    for ln in open(init):
        t = ln.split()
        if len(t) == 2:
            u = idx(int(t[0]), int(t[1]))
            if not inS[u] and cnt[u] == 0: add(u)
def save(S):
    with open(out, 'w') as f:
        for u in S: f.write("%d %d\n" % (u // H, u % H))
best = 0; bestS = []
tabu = [0] * n
it = 0
rr = random.randrange; rnd = random.random
lastsave = 0
while True:
    it += 1
    if it & 1023 == 0 and time.process_time() - t0 > TL: break
    v = -1
    for _ in range(60):
        u = rr(n)
        if inS[u]: continue
        c = cnt[u]
        if c == 0: v = u; break
        if c == 1 and tabu[u] < it: v = u; break
        if c == 2 and tabu[u] < it and rnd() < 0.002: v = u; break
    if v < 0: continue
    c = cnt[v]
    if c == 0:
        add(v)
        if size > best:
            best = size; bestS = [u for u in range(n) if inS[u]]
            if best > lastsave and time.process_time() - t0 > 1.0:
                save(bestS); lastsave = best
        continue
    blk = [(a, b) for a, b in pairs[v] if inS[a] and inS[b]]
    for a, b in blk:
        if inS[a] and inS[b]:
            r = a if rnd() < 0.5 else b
            rem(r); tabu[r] = it + 3 + rr(8)
    add(v)
save(bestS)
print("W", W, "H", H, "best", best, "iters", it)
g = [['.'] * H for _ in range(W)]
for u in bestS: g[u // H][u % H] = '#'
for row in g: print(''.join(row))
