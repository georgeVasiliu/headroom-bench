import sys, time, random, math, os
import numpy as np
D = os.path.dirname(os.path.abspath(__file__))
seed = int(sys.argv[1]); T_LIM = float(sys.argv[2]); T0 = float(sys.argv[3]); T1 = float(sys.argv[4])
out = os.path.join(D, sys.argv[5])
random.seed(seed)
K = 16
t_start = time.time()
pts = [(x, y, z) for x in range(3) for y in range(3) for z in range(3)]
# monomial basis deg<=2: 1,x,y,z,x2,y2,z2,xy,xz,yz
basis = np.array([[1, x, y, z, x*x, y*y, z*z, x*y, x*z, y*z] for (x, y, z) in pts], dtype=np.int64) % 3  # 27 x 10
forms = []
for a in range(3):
    for b in range(3):
        for c in range(3):
            v = (a, b, c); nz = [t for t in v if t]
            if nz and nz[0] == 1: forms.append(v)
coef = np.zeros((K, 10), dtype=np.int64)
for i in range(K):
    f = forms[i] if i < 13 else random.choice(forms)
    coef[i, 1:4] = f
cols = (coef @ basis.T) % 3  # K x 27

pairs = [[(j, l) for j in range(K) if j != c for l in range(j+1, K) if l != c] for c in range(K)]
PA = [np.array([p[0] for p in ps]) for ps in pairs]
PB = [np.array([p[1] for p in ps]) for ps in pairs]

def colscore(c, v):
    codes = 9*cols[PA[c]] + 3*cols[PB[c]] + v[None, :]
    s = np.sort(codes, axis=1)
    return int(np.count_nonzero(s[:, 1:] != s[:, :-1])) + len(pairs[c])

def total():
    t = 0
    for i in range(K):
        for j in range(i+1, K):
            for l in range(j+1, K):
                t += len(set((9*cols[i] + 3*cols[j] + cols[l]).tolist()))
    return t

score = total(); print('init27', score)
best = score; bestcols = cols.copy(); bestcoef = coef.copy()
it = 0; T = T0
while True:
    if it % 200 == 0:
        el = time.time() - t_start
        if el > T_LIM: break
        T = T0 * (T1/T0)**(el/T_LIM)
    it += 1
    c = random.randrange(K); m = random.randrange(10)
    oldc = int(coef[c, m]); newc = (oldc + 1 + random.randrange(2)) % 3
    v = (cols[c] + (newc - oldc) * basis[:, m]) % 3
    d = colscore(c, v) - colscore(c, cols[c])
    if d >= 0 or random.random() < math.exp(d / T):
        coef[c, m] = newc; cols[c] = v; score += d
        if score > best:
            best = score; bestcols = cols.copy(); bestcoef = coef.copy()
print('iters', it, 'best27', best, 'check', None)
cols = bestcols
print('recheck', total())
print('coef rows (1,x,y,z,x2,y2,z2,xy,xz,yz):')
for i in range(K): print(bestcoef[i].tolist())
per = []
for i in range(K):
    for j in range(i+1, K):
        for l in range(j+1, K):
            per.append(len(set((9*cols[i] + 3*cols[j] + cols[l]).tolist())))
print('hist27', np.bincount(per, minlength=28)[3:].tolist())
with open(out, 'w') as f:
    for r in range(27):
        f.write(' '.join(str(int(cols[i, r])) for i in range(K)) + '\n')
    for r in range(4):
        f.write(' '.join(str(random.randrange(3)) for i in range(K)) + '\n')
