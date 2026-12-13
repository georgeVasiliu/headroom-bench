import itertools, random, sys

N = 20

def count(L):
    n = len(L)
    tot = 0
    for r1 in range(n):
        a = L[r1]
        for r2 in range(r1+1, n):
            b = L[r2]
            # permutation sigma = f_r1 f_r2^-1 : symbol s -> ?
            # pos in row r2 of symbol s: invb[s]
            invb = [0]*n
            for c in range(n):
                invb[b[c]] = c
            # sigma(s) = a[invb[s]]
            seen = [False]*n
            cyc = 0
            for s in range(n):
                if not seen[s]:
                    t = s
                    ln = 0
                    while not seen[t]:
                        seen[t] = True
                        t = a[invb[t]]
                        ln += 1
                    if ln == 2:
                        cyc += 1
            tot += cyc
    return tot

def save(L, path='/work/solution.txt'):
    with open(path, 'w') as f:
        for row in L:
            f.write(' '.join(str(x) for x in row) + '\n')

def dihedral20():
    # elements (a, alpha), a in Z10, alpha in Z2; mult (a,al)*(b,be) = (a + (-1)^al b, al+be)
    els = [(a, al) for al in range(2) for a in range(10)]
    idx = {e: i for i, e in enumerate(els)}
    L = []
    for (a, al) in els:
        row = []
        for (b, be) in els:
            if al == 0:
                row.append(idx[((a+b) % 10, be)])
            else:
                row.append(idx[((a-b) % 10, (1+be) % 2)])
        L.append(row)
    return L

if __name__ == '__main__':
    L = dihedral20()
    print('dihedral', count(L))
    save(L)
