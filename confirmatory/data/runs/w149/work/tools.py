import itertools, random, sys

N = 20

def count_inter(L):
    n = len(L)
    # rows as permutations: pos[r][s] = column of symbol s in row r
    pos = [[0]*n for _ in range(n)]
    for r in range(n):
        for c in range(n):
            pos[r][L[r][c]] = c
    tot = 0
    # for each row pair, count 2-cycles of P_r^{-1}P_s : c -> pos[r][L[s][c]]
    for r in range(n):
        pr = pos[r]
        Lr = L[r]
        for s in range(r+1, n):
            Ls = L[s]
            seen = [False]*n
            cnt = 0
            for c in range(n):
                if seen[c]:
                    continue
                d = pr[Ls[c]]
                if d == c:
                    continue
                # cycle starting at c
                x = c
                ln = 0
                while not seen[x]:
                    seen[x] = True
                    x = pr[Ls[x]]
                    ln += 1
                if ln == 2:
                    cnt += 1
            tot += cnt
    return tot

def check_latin(L):
    n = len(L)
    for r in range(n):
        if sorted(L[r]) != list(range(n)): return False
    for c in range(n):
        if sorted(L[r][c] for r in range(n)) != list(range(n)): return False
    return True

def write_sol(L, path='/work/solution.txt'):
    with open(path, 'w') as f:
        for row in L:
            f.write(' '.join(map(str, row)) + '\n')

def read_sol(path='/work/solution.txt'):
    L = []
    for line in open(path):
        t = line.split()
        if t: L.append([int(x) for x in t])
    return L

def dihedral(n=20):
    # group D_n = Z_m x Z_2, m=n/2, elements (i,a), product (i,a)(j,b)=(i+(-1)^a j, a+b)
    m = n//2
    elems = [(i,a) for a in range(2) for i in range(m)]
    idx = {e:k for k,e in enumerate(elems)}
    L = [[0]*n for _ in range(n)]
    for r,(i,a) in enumerate(elems):
        for c,(j,b) in enumerate(elems):
            s = (i + (j if a==0 else -j)) % m
            L[r][c] = idx[(s,(a+b)%2)]
    return L

if __name__ == '__main__':
    L = dihedral(20)
    print(check_latin(L), count_inter(L))
    write_sol(L)
