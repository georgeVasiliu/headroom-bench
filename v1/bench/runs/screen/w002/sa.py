import sys, time, random, math, os
D = os.path.dirname(os.path.abspath(__file__))
T = float(sys.argv[1]); seed = int(sys.argv[2]); P = int(sys.argv[3]); UM = int(sys.argv[4])
start = sys.argv[5] if len(sys.argv) > 5 else None
T0 = float(sys.argv[6]) if len(sys.argv) > 6 else 3.0
random.seed(seed)
t0 = time.process_time()

def cost(A):
    A = list(A); s = set(); p = set()
    for i in range(len(A)):
        for j in range(i, len(A)):
            s.add(A[i] + A[j]); p.add(A[i] * A[j])
    return len(s) + len(p)

def smooth(P, M):
    r = []
    for n in range(1, M + 1):
        m = n
        for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
            if q > P: break
            while m % q == 0: m //= q
        if m == 1: r.append(n)
    return r

best = None; bc = 10**9
if start == 's7':
    best = smooth(7, 5000)[:100]; bc = cost(best)
elif start:
    best = [int(x) for x in open(start).read().split()]; bc = cost(best)
else:
    for q in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        s = smooth(q, 5000)[:100]
        if len(s) < 100: continue
        c = cost(s)
        print('smooth', q, s[-1], c)
        if c < bc: bc = c; best = s
print('start', bc, flush=True)
bestfile = os.path.join(D, 'best_%d.txt' % seed)
def save(A):
    open(bestfile, 'w').write('\n'.join(map(str, sorted(A))) + '\n')
save(best)

U = sorted(set(smooth(P, UM)) | set(best))
A = list(best); inA = set(A)
sc = {}; pc = {}
for i in range(100):
    for j in range(i, 100):
        s = A[i] + A[j]; sc[s] = sc.get(s, 0) + 1
        p = A[i] * A[j]; pc[p] = pc.get(p, 0) + 1
cur = len(sc) + len(pc)
assert cur == bc
it = 0; nU = len(U)
scg = sc.get; pcg = pc.get
while True:
    if it % 500 == 0:
        el = time.process_time() - t0
        if el > T: break
        temp = T0 * (1 - el / T) + 0.05
    it += 1
    i = random.randrange(100); x = A[i]
    y = U[random.randrange(nU)]
    if y in inA: continue
    # remove x
    d = 0
    for a in A:
        s = a + x
        c = sc[s]
        if c == 1: del sc[s]; d -= 1
        else: sc[s] = c - 1
        p = a * x
        c = pc[p]
        if c == 1: del pc[p]; d -= 1
        else: pc[p] = c - 1
    A[i] = y
    for a in A:
        s = a + y
        c = scg(s, 0)
        if c == 0: d += 1
        sc[s] = c + 1
        p = a * y
        c = pcg(p, 0)
        if c == 0: d += 1
        pc[p] = c + 1
    if d <= 0 or random.random() < math.exp(-d / temp):
        cur += d; inA.discard(x); inA.add(y)
        if cur < bc:
            bc = cur; best = list(A); save(best)
    else:
        for a in A:
            s = a + y
            c = sc[s]
            if c == 1: del sc[s]
            else: sc[s] = c - 1
            p = a * y
            c = pc[p]
            if c == 1: del pc[p]
            else: pc[p] = c - 1
        A[i] = x
        for a in A:
            s = a + x; sc[s] = scg(s, 0) + 1
            p = a * x; pc[p] = pcg(p, 0) + 1
print('iters', it, 'best', bc, 'score', 10100 - bc, 'max', max(best))
print(sorted(best))
