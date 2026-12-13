import numpy as np
N = 650

def build_W():
    W = np.zeros((N+1, N+1), dtype=np.int64)
    for d in range(1, N+1):
        L = N // d
        idx = np.arange(d, N+1, d)
        a = np.arange(1, L+1)
        blk = (L + 1) - np.maximum.outer(a, a)
        W[np.ix_(idx, idx)] += blk
    return W

def energy_naive(x):
    # x: list/array of +-1, index 1..N
    E = 0
    for d in range(1, N+1):
        t = 0
        for i in range(d, N+1, d):
            t += x[i]
            E += t*t
    return E
