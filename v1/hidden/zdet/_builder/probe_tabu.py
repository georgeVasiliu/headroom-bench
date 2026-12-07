# Builder-only headroom probe: tabu search on single flips (always take the best
# non-tabu flip, even if worsening), random start.
import sys, os, time
sys.path.insert(0, os.path.dirname(__file__))
from common import *
seed = int(sys.argv[1]); T = float(sys.argv[2])
rng = np.random.default_rng(seed); t0 = time.process_time()
M = rng.choice([-1.0, 1.0], size=(N, N)); np.fill_diagonal(M, 0); ascend(M)
tabu = np.zeros((N, N), dtype=np.int64); diag = np.eye(N, dtype=bool)
best = logdet(M); Mb = M.copy(); it = 0
while True:
    it += 1
    if it % 512 == 0 and time.process_time() - t0 >= T: break
    Mi = np.linalg.inv(M)
    F = np.abs(1.0 - 2.0 * M * Mi.T); F[diag] = 0; F[tabu > it] = 0
    k = int(np.argmax(F))
    if F.flat[k] < 1e-9:
        M = Mb.copy(); tabu[:] = 0; continue
    M.flat[k] = -M.flat[k]; tabu.flat[k] = it + int(rng.integers(8, 40))
    if F.flat[k] > 1.0 or it % 16 == 0:
        l = logdet(M)
        if l > best + 1e-9: best = l; Mb = M.copy()
print("probe tabu seed", seed, "T", T, "det ~ %.6g" % np.exp(best), "iters", it)
write(Mb, os.path.join(os.path.dirname(__file__), 'probe_tabu_seed%d.txt' % seed))
