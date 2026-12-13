import numpy as np

N = 650

def build():
    B = np.zeros((N, N))
    c = np.zeros(N)
    for d in range(1, N + 1):
        Ld = N // d
        idx = np.arange(d - 1, N, d)
        k = np.arange(1, Ld + 1)
        add = Ld - np.maximum.outer(k, k) + 1
        B[np.ix_(idx, idx)] += add
        c[idx] += (Ld - k + 1)
    return B, c

def energy_slow(x):
    E = 0
    for d in range(1, N + 1):
        s = 0
        for i in range(d, N + 1, d):
            s += int(x[i - 1])
            E += s * s
    return E

def energy_np(x):
    E = 0
    for d in range(1, N + 1):
        s = np.cumsum(x[d - 1::d])
        E += float((s * s).sum())
    return int(round(E))
