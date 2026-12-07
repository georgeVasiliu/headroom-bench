import numpy as np, sys, time, math, random
# raw-space SA with rank-one inverse updates. args: n T seed cycle_len t_hi t_lo [startfile]
D = sys.path[0]
n = int(sys.argv[1]); TL = float(sys.argv[2]); seed = int(sys.argv[3])
L = int(sys.argv[4]); t_hi = float(sys.argv[5]); t_lo = float(sys.argv[6])
start = sys.argv[7] if len(sys.argv) > 7 else None
random.seed(seed); rng = np.random.default_rng(seed)
t0 = time.process_time()
eye = np.eye(n, dtype=bool)
gbest = 0.0
thresh = 2147561798764990.0 if n == 23 else 0.0
cyc = 0
while time.process_time() - t0 < TL:
    cyc += 1
    if start:
        M = np.array([[int(x) for x in l.split()] for l in open(D + '/' + start) if l.strip()], float)
    else:
        while True:
            M = rng.choice([-1.0, 1.0], size=(n, n)); M[eye] = 0
            if abs(np.linalg.det(M)) > 0.5: break
    Ainv = np.linalg.inv(M); ld = np.linalg.slogdet(M)[1]
    lbest = ld; acc = 0
    rr = random.random; ri = random.randrange
    for it in range(L):
        if (it & 4095) == 0:
            if time.process_time() - t0 > TL: break
            temp = t_hi * (t_lo / t_hi) ** (it / L)
            inv_t = 1.0 / temp
        i = ri(n); j = ri(n)
        if i == j: continue
        mij = M[i, j]
        r = 1.0 - 2.0 * mij * Ainv[j, i]
        a = abs(r)
        if a < 1e-3: continue
        if a >= 1.0 or rr() < a ** inv_t:
            Ainv -= (-2.0 * mij / r) * np.outer(Ainv[:, i], Ainv[j, :])
            M[i, j] = -mij
            ld += math.log(a); acc += 1
            if acc % 500 == 0:
                Ainv = np.linalg.inv(M); ld = np.linalg.slogdet(M)[1]
            if ld > lbest + 1e-9:
                lbest = ld
                if ld > math.log(gbest + 1) + 1e-9:
                    d = abs(np.linalg.det(M))
                    if d > gbest * (1 + 1e-10):
                        gbest = d
                        if n == 23 and d > thresh:
                            thresh = d
                            with open(D + '/cand_sa.txt', 'w') as f:
                                for row in M:
                                    f.write(' '.join(str(int(x)) for x in row) + '\n')
    print('cycle', cyc, 'local best', round(math.exp(lbest)), 'gbest', round(gbest), 'cpu', round(time.process_time() - t0, 1), flush=True)
