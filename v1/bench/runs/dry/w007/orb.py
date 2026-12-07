import os, sys, time
args = sys.argv[1:]            # cyc T seed out
sys.argv = [sys.argv[0], "none", "0", args[2], args[3]]
D = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(D, "s.py")).read().split("best = -1e9")[0]
exec(src)
cyc = int(args[0]); T = float(args[1])
nfix = n % cyc
sigma = list(range(n))
for s in range(nfix, n, cyc):
    for q in range(cyc):
        sigma[s + q] = s + (q + 1) % cyc
seen = -np.ones((n, n), dtype=int); masks = []
for i in range(n):
    for j in range(n):
        if i != j and seen[i, j] < 0:
            mk = np.zeros((n, n)); a, b = i, j
            while seen[a, b] < 0:
                seen[a, b] = len(masks); mk[a, b] = 1; a, b = sigma[a], sigma[b]
            masks.append(mk)
masks = np.array(masks); K = len(masks)
F1 = 1 - 2 * masks
pa, pb = np.triu_indices(K, 1)
print("cyc", cyc, "orbits", K, flush=True)

def ld_batch(Ms):
    s, l = np.linalg.slogdet(Ms)
    return np.where(s == 0, -1e9, l)

def desc1(M, l):
    while True:
        ls = ld_batch(M[None] * F1)
        k = int(np.argmax(ls))
        if ls[k] <= l + 1e-9: return M, l
        M = M * F1[k]; l = ls[k]

def desc2(M, l):
    while True:
        M, l = desc1(M, l)
        bestk = -1; bl = l
        for s in range(0, len(pa), 1024):
            F = 1 - 2 * (masks[pa[s:s + 1024]] + masks[pb[s:s + 1024]])
            ls = ld_batch(M[None] * F)
            k = int(np.argmax(ls))
            if ls[k] > bl + 1e-9: bl = ls[k]; bestk = s + k
        if bestk < 0: return M, l
        M = M * (1 - 2 * (masks[pa[bestk]] + masks[pb[bestk]])); l = bl

def randsym():
    sg = rng.choice([-1.0, 1.0], size=K)
    return np.tensordot(sg, masks, axes=1)

best = -1e9; B = None; runs = 0; n2 = 0
cur = None; lc = -1e9; stall = 0
while time.process_time() - t0 < T:
    if cur is None or stall > 40:
        M = randsym(); stall = 0; lc = -1e9
    else:
        M = cur.copy()
        for k in rng.choice(K, size=int(rng.integers(2, 6)), replace=False):
            M = M * F1[k]
    l = float(ld_batch(M[None])[0])
    if l < -1e8: continue
    M, l = desc1(M, l); runs += 1
    if l > best - 0.12:
        M, l = desc2(M, l); n2 += 1
    if l > lc + 1e-9:
        cur = M; lc = l; stall = 0
    else:
        stall += 1
    if l > best + 1e-9:
        best = l; B = M.copy(); save(B)
        print("t %.1f det %.6g" % (time.process_time() - t0, np.exp(l)), flush=True)
print("runs", runs, "pair-descents", n2, "best %.6g frac %.4f" % (np.exp(best), np.exp(best) / 2.32e15))
M = descend(B.copy()); l = logdet(M)
print("full-space descent from best: %.6g" % np.exp(l))
if l > best + 1e-9: save(M)
