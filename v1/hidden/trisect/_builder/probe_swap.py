# Builder-only headroom probe (NOT the plain local search): add / (1,1)-swap walk with
# plateau moves and a short tabu on re-adding removed points.
import sys, os, time, random
sys.path.insert(0, os.path.dirname(__file__))
from common import *
seed = int(sys.argv[1]); T = float(sys.argv[2])
random.seed(seed); t0 = time.process_time()
cells = [(a, b) for a in range(N) for b in range(N)]
def blockers(v, S):
    """list of pairs (s,t) of S-members forming a forbidden triple with v"""
    vx, vy = v; out = []
    for s in S:
        sx, sy = s
        dx = vx - sx; dy = vy - sy
        if dx % 3 == 0 and dy % 3 == 0:
            ex = dx // 3; ey = dy // 3
            t = (sx + ex, sy + ey)
            if t in S: out.append((s, t))
            t = (vx - ex, vy - ey)
            if t in S: out.append((s, t))
        t = (3 * vx - 2 * sx, 3 * vy - 2 * sy)
        if t in S: out.append((s, t))
    return out
S = set()
for v in random.sample(cells, len(cells)):
    if ok_add(v, S): S.add(v)
best = set(S); tabu = {}; it = 0
while time.process_time() - t0 < T:
    it += 1
    v = random.choice(cells)
    if v in S or tabu.get(v, 0) > it: continue
    bl = blockers(v, S)
    if not bl: S.add(v)
    else:
        common = set(bl[0])
        for p in bl[1:]:
            common &= set(p)
            if not common: break
        if common:
            x = random.choice(sorted(common)); S.discard(x); S.add(v); tabu[x] = it + 300
    if len(S) > len(best): best = set(S)
print("probe swap seed", seed, "T", T, len(best))
write(best, os.path.join(os.path.dirname(__file__), 'probe_seed%d.txt' % seed))
