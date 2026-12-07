import itertools, random, os
D = os.path.dirname(os.path.abspath(__file__))
pts = []
for v in itertools.product(range(3), repeat=3):
    nz = [a for a in v if a]
    if nz and nz[0] == 1: pts.append(v)
X = list(itertools.product(range(3), repeat=3))
for var in 'BCD':
    random.seed(ord(var))
    if var == 'B':
        ex = [[(x[0]*x[1]+x[2]) % 3 for x in X], [(x[1]*x[2]+x[0]) % 3 for x in X], [(x[2]*x[0]+x[1]) % 3 for x in X]]
    elif var == 'C':
        ex = []
        for _ in range(3):
            c = [0]*9+[1]*9+[2]*9; random.shuffle(c); ex.append(c)
    else:
        ex = [[(x[0]*x[1]*x[2]+x[0]+x[1]) % 3 for x in X], [(x[0]*x[0]+x[1]*x[1]+x[2]) % 3 for x in X], [(x[0]*x[1]+x[1]*x[2]+x[2]*x[0]+x[0]) % 3 for x in X]]
    rows = []
    for k, x in enumerate(X):
        rows.append([sum(a*b for a, b in zip(p, x)) % 3 for p in pts] + [e[k] for e in ex])
    for _ in range(4): rows.append([random.randrange(3) for _ in range(16)])
    open(os.path.join(D, 'init_%s.txt' % var), 'w').write('\n'.join(' '.join(map(str, r)) for r in rows) + '\n')
