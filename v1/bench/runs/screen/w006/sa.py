import sys, random, math, time, os
D = os.path.dirname(os.path.abspath(__file__))
TL = float(sys.argv[1]); M = int(sys.argv[2]); P = int(sys.argv[3]); T0 = float(sys.argv[4]); T1 = float(sys.argv[5])
start = sys.argv[6]; seed = int(sys.argv[7]); out = sys.argv[8]
random.seed(seed)
t0 = time.process_time()

def lpf(n):
    p = 2; m = 1
    while p * p <= n:
        while n % p == 0:
            n //= p; m = p
        p += 1
    return max(m, n) if n > 1 else m

pool = [n for n in range(1, M + 1) if lpf(n) <= P]
if start.startswith('smooth'):
    Q = int(start[6:])
    A = [n for n in pool if lpf(n) <= Q][:100]
    if len(A) < 100:
        A += [n for n in pool if n not in A][:100 - len(A)]
else:
    A = [int(x) for x in open(os.path.join(D, start)).read().split()]
    for a in A:
        if a not in pool: pool.append(a)
MX = max(pool)
sc = [0] * (2 * MX + 1)
pc = {}
cost = 0
for i in range(100):
    for j in range(i, 100):
        s = A[i] + A[j]
        if sc[s] == 0: cost += 1
        sc[s] += 1
        p = A[i] * A[j]
        v = pc.get(p, 0)
        if v == 0: cost += 1
        pc[p] = v + 1
inA = set(A)
best = cost; bestA = list(A)
print('init', cost, 'pool', len(pool), flush=True)

def save():
    with open(os.path.join(D, out), 'w') as f:
        f.write('\n'.join(str(a) for a in sorted(bestA)) + '\n')

def remove(x):
    # A still contains x
    d = 0
    for a in A:
        s = x + a
        c = sc[s] - 1; sc[s] = c
        if c == 0: d -= 1
        p = x * a
        c = pc[p] - 1; pc[p] = c
        if c == 0: d -= 1
    return d

def add(y):
    # A already contains y
    d = 0
    for a in A:
        s = y + a
        c = sc[s]; sc[s] = c + 1
        if c == 0: d += 1
        p = y * a
        c = pc.get(p, 0); pc[p] = c + 1
        if c == 0: d += 1
    return d

it = 0
T = T0
npool = len(pool)
lastsave = best
while True:
    if it & 1023 == 0:
        el = time.process_time() - t0
        if el > TL: break
        T = T0 * (T1 / T0) ** (el / TL)
        if len(pc) > 400000:
            pc = {k: v for k, v in pc.items() if v}
        if best < lastsave:
            save(); lastsave = best
    it += 1
    i = random.randrange(100)
    y = pool[random.randrange(npool)]
    if y in inA: continue
    x = A[i]
    d = remove(x)
    A[i] = y
    d += add(y)
    if d <= 0 or random.random() < math.exp(-d / T):
        cost += d
        inA.discard(x); inA.add(y)
        if cost < best:
            best = cost; bestA = list(A)
    else:
        remove(y)
        A[i] = x
        add(x)
save()
print('iters', it, 'final', cost, 'best', best, 'score', 10100 - best)
print(sorted(bestA))
