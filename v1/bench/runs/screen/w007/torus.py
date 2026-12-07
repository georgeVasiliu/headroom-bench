import sys, os, time, json
D = os.path.dirname(os.path.abspath(__file__))
PIECE = ((0, 0), (0, 1), (0, 2), (0, 3), (1, 1), (2, 0), (2, 1))
shapes = set()
cur = list(PIECE)
for _ in range(4):
    cur = [(y, -x) for (x, y) in cur]
    for s in (cur, [(-x, y) for (x, y) in cur]):
        mx = min(c[0] for c in s); my = min(c[1] for c in s)
        shapes.add(tuple(sorted((c[0] - mx, c[1] - my) for c in s)))
shapes = sorted(shapes)

def solve(w, h, wrapx, tlimit, wrapy=True):
    """region w cols x h rows; x wraps if wrapx. returns list of pieces (cells) or None / 'TO'"""
    # index order: inner dimension = smaller
    if w <= h:
        idx = lambda x, y: y * w + x
    else:
        idx = lambda x, y: x * h + y
    n = w * h
    cover = [[] for _ in range(n)]
    seen = set()
    for s in shapes:
        sw = max(c[0] for c in s) + 1
        if (wrapx and sw > w) or (max(c[1] for c in s) + 1 > h):
            continue
        for y in range(h):
            for x in range(w):
                cells = []
                ok = True
                for dx, dy in s:
                    xx = x + dx; yy = y + dy
                    if yy >= h: yy -= h
                    if xx >= w:
                        if wrapx: xx -= w
                        else: ok = False; break
                    cells.append((xx, yy))
                if not ok or len(set(cells)) != 7:
                    continue
                m = 0
                for c in cells: m |= 1 << idx(*c)
                if m in seen: continue
                seen.add(m)
                for c in cells:
                    cover[idx(*c)].append((m, cells))
    full = (1 << n) - 1
    t_end = time.process_time() + tlimit
    sol = []
    cnt = [0]
    def rec(m):
        if m == full:
            return True
        cnt[0] += 1
        if cnt[0] & 1023 == 0 and time.process_time() > t_end:
            raise TimeoutError
        inv = ~m
        p = (inv & -inv).bit_length() - 1
        for pm, cells in cover[p]:
            if not (m & pm):
                sol.append(cells)
                if rec(m | pm):
                    return True
                sol.pop()
        return False
    try:
        if rec(0):
            return [list(c) for c in sol]
        return None
    except TimeoutError:
        return 'TO'

found = {}
mode = sys.argv[1]
cfgs = []
if mode == 'rect':
    tl = float(sys.argv[2])
    for w in (7, 14, 21, 28):
        for h in range(4, 24):
            if h % 7 == 0 and h < w: continue
            if w * h > 340: continue
            cfgs.append((w, h, False, tl))
else:
    tl = float(sys.argv[2])
    for h in range(4, 15):
        for p in ((7, 14) if h % 7 else tuple(range(4, h + 1))):
            cfgs.append((p, h, True, tl))
for w, h, wr, tl in cfgs:
    r = solve(w, h, wr, tl)
    tag = "%s_%d_%d" % ('tor' if wr else 'rect', w, h)
    if r is None: print(tag, "none")
    elif r == 'TO': print(tag, "timeout")
    else:
        print(tag, "FOUND")
        found[tag] = r
    sys.stdout.flush()
fn = os.path.join(D, "found_%s.json" % mode)
json.dump(found, open(fn, "w"))
