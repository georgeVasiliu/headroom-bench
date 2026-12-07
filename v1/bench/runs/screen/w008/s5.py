import sys, time, os, json
sys.setrecursionlimit(10000)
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
class Abort(Exception): pass

def get_plc(W, H):
    ix = lambda x, y: x * H + y
    plc = [[] for _ in range(W * H)]
    for sh in shapes:
        w = max(c[0] for c in sh) + 1; h = max(c[1] for c in sh) + 1
        for x in range(W - w + 1):
            for y in range(H - h + 1):
                ids = [ix(x + dx, y + dy) for dx, dy in sh]
                m = 0
                for i in ids: m |= 1 << i
                plc[min(ids)].append(m)
    return plc

def decode(sol, H):
    out = []
    for m in sol:
        cs = []
        while m:
            low = m & -m; i = low.bit_length() - 1
            cs.append((i // H, i % H)); m ^= low
        out.append(cs)
    return out

def explore(H, W, cap):
    plc = get_plc(W, H)
    full = (1 << (W * H)) - 1
    seen = set(); sol = []; found = {}; nodes = [0]
    def rec(free):
        if free in seen: return
        seen.add(free)
        nodes[0] += 1
        if nodes[0] > cap: raise Abort()
        if free == 0:
            found.setdefault(W, list(sol)); return
        low = free & -free
        c = low.bit_length() - 1
        if c % H == 0 and c and free == full & ~(low - 1):
            found.setdefault(c // H, list(sol))
        for m in plc[c]:
            if m & free == m:
                sol.append(m); rec(free ^ m); sol.pop()
    try:
        rec(full); done = True
    except Abort:
        done = False
    return found, done, nodes[0]

def search(H, W, need, cap):
    plc = get_plc(W, H)
    full = (1 << (W * H)) - 1
    sol = []; failed = set(); nodes = [0]
    def rec(free, need, waste):
        if need == 0: return True
        nodes[0] += 1
        if nodes[0] > cap: raise Abort()
        key = (free, need)
        if key in failed: return False
        low = free & -free
        c = low.bit_length() - 1
        for m in plc[c]:
            if m & free == m:
                sol.append(m)
                if rec(free ^ m, need - 1, waste): return True
                sol.pop()
        if waste > 0 and rec(free ^ low, need, waste - 1): return True
        failed.add(key)
        return False
    try:
        r = rec(full, need, W * H - 7 * need)
    except Abort:
        return None, nodes[0]
    return (list(sol) if r else False), nodes[0]

mode = sys.argv[1]
out = {}
fn = os.path.join(D, "rects_%s.json" % mode)
if mode == "explore":
    cap = int(sys.argv[2])
    for H in map(int, sys.argv[3:]):
        t = time.process_time()
        found, done, nd = explore(H, N, cap)
        print("H", H, "rect widths", sorted(found), "complete" if done else "capped", nd, round(time.process_time() - t, 1), flush=True)
        for w, sol in found.items():
            out["%d,%d" % (H, w)] = decode(sol, H)
        json.dump(out, open(fn, "w"))
else:
    cap = int(sys.argv[2]); W = int(sys.argv[3])
    for H in map(int, sys.argv[4:]):
        mx = H * W // 7
        for need in range(mx, mx - 4, -1):
            t = time.process_time()
            sol, nd = search(H, W, need, cap)
            print("H", H, "W", W, "need", need, "of", mx, "->", "FOUND" if sol else ("capped" if sol is None else "impossible"), nd, round(time.process_time() - t, 1), flush=True)
            if sol:
                out["%d,%d" % (H, W)] = decode(sol, H)
                json.dump(out, open(os.path.join(D, "strips_%d.json" % W), "w"))
                break
