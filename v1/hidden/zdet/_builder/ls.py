# plain random-restart local search: random +-1 off-diagonal matrix, steepest-ascent
# single-entry flips to a local optimum of |det|, keep the best over restarts.
import sys, os, time
sys.path.insert(0, os.path.dirname(__file__))
from common import *
seed = int(sys.argv[1]); T = float(sys.argv[2]) if len(sys.argv) > 2 else 240
rng = np.random.default_rng(seed); t0 = time.process_time()
best = None; bl = -1e300; rep30 = None; nr = 0
while time.process_time() - t0 < T:
    M = rng.choice([-1.0, 1.0], size=(N, N)); np.fill_diagonal(M, 0)
    ascend(M); l = logdet(M); nr += 1
    if l > bl: bl = l; best = M.copy()
    if rep30 is None and time.process_time() - t0 >= 30:
        rep30 = bl; print("seed", seed, "t=30 det ~ %.6g" % np.exp(bl), flush=True)
print("seed", seed, "t=%g det ~ %.6g restarts %d" % (T, np.exp(bl), nr), flush=True)
write(best, os.path.join(os.path.dirname(__file__), 'ls_seed%d.txt' % seed))
