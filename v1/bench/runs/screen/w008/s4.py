import sys, time, os, random
D = os.path.dirname(os.path.abspath(__file__))
N = 47
PIECE = ((0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (2, 0), (2, 1))
def norm(cells):
    mx = min(c[0] for c in cells); my = min(c[1] for c in cells)
    return tuple(sorted((c[0] - mx, c[1] - my) for c in cells))
shapes = set()
cur = list(PIECE)
for _ in range(4):
    cur = [(y, -x) for (x, y) in cur]
    shapes.add(norm(cur)); shapes.add(norm([(-x, y) for (x, y) in cur]))
shapes = sorted(shapes)
TL = float(sys.argv[1]); seed = int(sys.argv[2]); CAP = int(sys.argv[3]) if len(sys.argv) > 3 else 4000
rnd = random.Random(seed)
T0 = time.process_time()

def read(path):
    ps = []
    for ln in open(path):
        t = ln.split()
        if t:
            v = list(map(int, t))
            ps.append(tuple((v[2 * i], v[2 * i + 1]) for i in range(7)))
    return ps
def write(ps, path):
    with open(path + ".tmp", "w") as f:
        for p in ps:
            f.write(" ".join("%d %d" % c for c in p) + "\n")
    os.replace(path + ".tmp", path)

pieces = set(read(os.path.join(D, "solution.txt")))
owner = {}
for p in pieces:
    for c in p: owner[c] = p

plc_cache = {}
def get_plc(W, H):
    key = (W, H)
    if key in plc_cache: return plc_cache[key]
    if W >= H: ix = lambda x, y: x * H + y
    else: ix = lambda x, y: y * W + x
    plc = [[] for _ in range(W * H)]
    for sh in shapes:
        w = max(c[0] for c in sh) + 1; h = max(c[1] for c in sh) + 1
        for x in range(W - w + 1):
            for y in range(H - h + 1):
                ids = [ix(x + dx, y + dy) for dx, dy in sh]
                m = 0
                for i in ids: m |= 1 << i
                plc[min(ids)].append(m)
    cells = [None] * (W * H)
    for x in range(W):
        for y in range(H):
            cells[ix(x, y)] = (x, y)
    plc_cache[key] = (plc, cells, ix)
    return plc_cache[key]

class Abort(Exception): pass

def search(free, need, plc, cap, randomize):
    waste = bin(free).count("1") - 7 * need
    if waste < 0: return None
    sol = []; failed = set(); nodes = [0]
    def rec(free, need, waste):
        if need == 0: return True
        nodes[0] += 1
        if nodes[0] > cap: raise Abort()
        key = (free, need)
        if key in failed: return False
        low = free & -free
        c = low.bit_length() - 1
        lst = plc[c]
        if randomize:
            lst = rnd.sample(lst, len(lst))
            if waste > 0 and rnd.random() < 0.1:
                if rec(free ^ low, need, waste - 1): return True
                waste_done = True
            else: waste_done = False
        else: waste_done = False
        for m in lst:
            if m & free == m:
                sol.append(m)
                if rec(free ^ m, need - 1, waste): return True
                sol.pop()
        if waste > 0 and not waste_done:
            if rec(free ^ low, need, waste - 1): return True
        failed.add(key)
        return False
    try:
        if rec(free, need, waste): return sol
    except Abort:
        return None
    return None

def empties():
    return [(x, y) for x in range(N) for y in range(N) if (x, y) not in owner]

best = len(pieces)
print("start", best, flush=True)
it = 0; imp = 0; plat = 0
emp = empties()
while time.process_time() - T0 < TL:
    it += 1
    L = rnd.randint(12, 24); S = rnd.randint(6, 10)
    if L * S > 220: continue
    W, H = (L, S) if rnd.random() < 0.5 else (S, L)
    ex, ey = rnd.choice(emp)
    x0 = min(max(ex - rnd.randint(0, W - 1), 0), N - W)
    y0 = min(max(ey - rnd.randint(0, H - 1), 0), N - H)
    plc, cells, ix = get_plc(W, H)
    inside = set(); free = 0; nempty = 0
    for x in range(W):
        for y in range(H):
            c = (x0 + x, y0 + y)
            p = owner.get(c)
            if p is None:
                free |= 1 << ix(x, y); nempty += 1
            else:
                inside.add(p)
    rem = [p for p in inside if all(x0 <= cx < x0 + W and y0 <= cy < y0 + H for cx, cy in p)]
    if nempty < 7: continue
    for p in rem:
        for cx, cy in p: free |= 1 << ix(cx - x0, cy - y0)
    k = len(rem)
    sol = search(free, k + 1, plc, CAP, False)
    gain = 1
    if sol is None:
        if rnd.random() < 0.3:
            sol = search(free, k, plc, 1500, True); gain = 0
        if sol is None: continue
    for p in rem:
        pieces.discard(p)
        for c in p: del owner[c]
    for m in sol:
        cs = []
        while m:
            low = m & -m
            lx, ly = cells[low.bit_length() - 1]
            cs.append((x0 + lx, y0 + ly)); m ^= low
        p = tuple(cs)
        assert norm(p) in shapes
        pieces.add(p)
        for c in p:
            assert c not in owner
            owner[c] = p
    emp = empties()
    if gain:
        imp += 1; best = len(pieces)
        write(sorted(pieces), os.path.join(D, "solution.txt"))
        print("improved", best, "it", it, "t", round(time.process_time() - T0, 1), flush=True)
    else: plat += 1
write(sorted(pieces), os.path.join(D, "solution.txt"))
print("end", len(pieces), "iters", it, "plateau", plat, "t", round(time.process_time() - T0, 1))
