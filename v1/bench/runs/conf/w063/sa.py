import sys, os, time, math, random
import numpy as np

D = os.path.dirname(os.path.abspath(__file__))
SOL = os.path.join(D, 'solution.txt')
R, K = 31, 16
TL = float(sys.argv[1]); T0 = float(sys.argv[2]); T1 = float(sys.argv[3])
seed = int(sys.argv[4]); init = sys.argv[5] if len(sys.argv) > 5 else 'rand'
random.seed(seed); np.random.seed(seed)
t_start = time.process_time()

triples = [(i, j, l) for i in range(K) for j in range(i + 1, K) for l in range(j + 1, K)]
NT = len(triples)

def full(M):
    cnt = np.zeros(NT * 27, dtype=np.int32)
    for t, (i, j, l) in enumerate(triples):
        code = t * 27 + 9 * M[:, i] + 3 * M[:, j] + M[:, l]
        np.add.at(cnt, code, 1)
    return cnt

def load(p):
    return np.array([[int(x) for x in ln.split()] for ln in open(p) if ln.split()], dtype=np.int64)

def save(M, p):
    with open(p + '.tmp', 'w') as f:
        for r in range(R):
            f.write(' '.join(str(int(x)) for x in M[r]) + '\n')
    os.replace(p + '.tmp', p)

filescore = int((full(load(SOL)) > 0).sum())
if init == 'rand':
    M = np.random.randint(0, 3, size=(R, K)).astype(np.int64)
else:
    M = load(init)
cnt = full(M)
score = int((cnt > 0).sum())

# per column tables
A = []; B = []; MA = []; MB = []; MC = []; BASE = []
for c in range(K):
    a = []; b = []; ma = []; mb = []; mc = []; base = []
    for t, tr in enumerate(triples):
        if c in tr:
            p = tr.index(c)
            o = [q for q in range(3) if q != p]
            a.append(tr[o[0]]); b.append(tr[o[1]])
            ma.append(3 ** (2 - o[0])); mb.append(3 ** (2 - o[1])); mc.append(3 ** (2 - p))
            base.append(t * 27)
    A.append(np.array(a)); B.append(np.array(b)); MA.append(np.array(ma)); MB.append(np.array(mb))
    MC.append(np.array(mc)); BASE.append(np.array(base))

best = score; bestM = M.copy()
print('start', score, 'file', filescore, flush=True)
it = 0; T = T0
rnd = random.random; rint = random.randrange
lastsave = 0.0
cnz = np.count_nonzero
while True:
    if it & 1023 == 0:
        el = time.process_time() - t_start
        if el > TL: break
        T = T0 * (T1 / T0) ** (el / TL)
        if it % (1024 * 400) == 0:
            print('t %.1f T %.3f cur %d best %d' % (el, T, score, best), flush=True)
        if best > filescore and el - lastsave > 5:
            save(bestM, SOL); filescore = best; lastsave = el
    it += 1
    r = rint(R); c = rint(K)
    row = M[r]
    vo = row[c]
    vn = (vo + 1 + rint(2)) % 3
    rest = row[A[c]] * MA[c] + row[B[c]] * MB[c] + BASE[c]
    io = rest + MC[c] * vo
    inn = rest + MC[c] * vn
    d = cnz(cnt[inn] == 0) - cnz(cnt[io] == 1)
    if d >= 0 or rnd() < math.exp(d / T):
        cnt[io] -= 1; cnt[inn] += 1
        row[c] = vn
        score += d
        if score > best:
            best = score; bestM = M.copy()
assert int((full(bestM) > 0).sum()) == best
if best > filescore:
    save(bestM, SOL)
save(bestM, os.path.join(D, 'best_%d.txt' % seed))
print('iters', it, 'final', score, 'best', best, flush=True)
