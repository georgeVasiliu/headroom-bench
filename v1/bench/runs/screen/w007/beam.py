import sys, random, os, time
N = 47
NN = N * N
W = int(sys.argv[1]); seed = int(sys.argv[2])
TR = int(sys.argv[3]) if len(sys.argv) > 3 else 0
random.seed(seed)
D = os.path.dirname(os.path.abspath(__file__))
PIECE = ((0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (2, 0), (2, 1))
shapes = set()
cur = list(PIECE)
for _ in range(4):
    cur = [(y, -x) for (x, y) in cur]
    for s in (cur, [(-x, y) for (x, y) in cur]):
        a = min(s, key=lambda c: (c[1], c[0]))
        shapes.add(tuple(sorted((c[0] - a[0], c[1] - a[1]) for c in s)))
shapes = sorted(shapes)
assert len(shapes) == 8
# per x: list of (relmask, dymax, shapeidx)
PL = []
for x in range(N):
    l = []
    for i, s in enumerate(shapes):
        if all(0 <= x + dx < N for dx, dy in s):
            l.append((sum(1 << (dy * N + dx) for dx, dy in s), max(dy for dx, dy in s), i))
    PL.append(l)
FULL = (1 << NN) - 1
COL0 = sum(1 << (y * N) for y in range(N))
COLL = COL0 << (N - 1)
NC0 = FULL & ~COL0
NCL = FULL & ~COLL

def iso(m):
    E = FULL & ~m
    nb = ((E << 1) & NC0) | ((E >> 1) & NCL) | ((E << N) & FULL) | (E >> N)
    return (E & ~nb).bit_count()

buckets = [None] * (NN + 1)
buckets[0] = {0: (0, 0.0, 0, None, None)}
final = None
rnd = random.random
t0 = time.time()
for pos in range(NN):
    b = buckets[pos]
    if not b:
        continue
    buckets[pos] = None
    items = sorted(b.items(), key=lambda kv: (kv[1][0], kv[1][1]))[:W]
    y, x = divmod(pos, N)
    pl = [(r << pos, i) for (r, dm, i) in PL[x] if y + dm < N]
    bit = 1 << pos
    for m, st in items:
        holes = st[2]
        for pm, i in pl + [(bit, -1)]:
            if m & pm:
                continue
            nm = m | pm
            nh = holes + (1 if i < 0 else 0)
            inv = ~nm
            t = (inv & -inv).bit_length() - 1
            if t >= NN:
                if final is None or nh < final[0]:
                    final = (nh, (st, pos, i))
                continue
            key = nh + iso(nm)
            nb = buckets[t]
            if nb is None:
                nb = buckets[t] = {}
            o = nb.get(nm)
            if o is None or key < o[0]:
                nb[nm] = (key, rnd(), nh, st, (pos, i))
print("holes", final[0], "pieces", (NN - final[0]) // 7, "time", time.time() - t0)
# reconstruct
lines = []
st, pos, i = final[1]
while True:
    if i >= 0:
        y, x = divmod(pos, N)
        cells = [(x + dx, y + dy) for dx, dy in shapes[i]]
        if TR:
            cells = [(b_, a_) for a_, b_ in cells]
        lines.append(" ".join("%d %d" % c for c in cells))
    if st[3] is None:
        break
    pos, i = st[4]
    st = st[3]
bf = os.path.join(D, "best.txt")
best = int(open(bf).read()) if os.path.exists(bf) else 1
if len(lines) > best:
    open(os.path.join(D, "solution.txt"), "w").write("\n".join(lines) + "\n")
    open(bf, "w").write(str(len(lines)))
    print("saved", len(lines))
