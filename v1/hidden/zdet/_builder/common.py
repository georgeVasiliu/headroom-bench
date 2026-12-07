import numpy as np
N = 23
def ascend(M):
    """steepest-ascent single-entry flips on |det|; M float array modified in place"""
    off = ~np.eye(N, dtype=bool)
    while True:
        try: Mi = np.linalg.inv(M)
        except np.linalg.LinAlgError: return M
        F = np.abs(1.0 - 2.0 * M * Mi.T)     # |det| multiplier if (i,j) flipped
        F[~off] = 0
        k = int(np.argmax(F))
        if F.flat[k] <= 1.0 + 1e-9: return M
        M.flat[k] = -M.flat[k]
def logdet(M):
    s, l = np.linalg.slogdet(M); return l if s != 0 else -1e300
def write(M, path):
    with open(path, 'w') as f:
        for r in M: f.write(" ".join("%d" % int(round(x)) for x in r) + "\n")
