# plain random-restart local search: random maximal set, then repeatedly remove k
# random points and refill greedily in random order; accept if not worse.
# restart after STALL non-improving iterations. usage: ls.py seed [total_seconds]
import sys, os, time, random
sys.path.insert(0, os.path.dirname(__file__))
from common import *
seed = int(sys.argv[1]); T = float(sys.argv[2]) if len(sys.argv) > 2 else 240
random.seed(seed); t0 = time.process_time()
cells = [(a, b) for a in range(N) for b in range(N)]
def fill(S):
    c = cells[:]; random.shuffle(c)
    for v in c:
        if v not in S and ok_add(v, S): S.add(v)
best = set(); rep30 = None
while time.process_time() - t0 < T:
    S = set(); fill(S); stall = 0
    while stall < 150 and time.process_time() - t0 < T:
        k = random.randint(1, 4)
        S2 = set(S)
        for v in random.sample(sorted(S2), k): S2.discard(v)
        fill(S2)
        if len(S2) >= len(S):
            stall = 0 if len(S2) > len(S) else stall + 1
            S = S2
        else: stall += 1
        if len(S) > len(best): best = set(S)
        if rep30 is None and time.process_time() - t0 >= 30:
            rep30 = len(best); print("seed", seed, "t=30", rep30, flush=True)
print("seed", seed, "t=%g" % T, len(best), flush=True)
write(best, os.path.join(os.path.dirname(__file__), 'ls_seed%d.txt' % seed))
