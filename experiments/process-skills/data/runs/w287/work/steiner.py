import itertools, random, sys

V = 19
# find cyclic STS(19): 3 base blocks in Z_19 whose differences cover each nonzero residue once
def diffcover(blocks):
    cnt = {}
    for B in blocks:
        for i in range(3):
            for j in range(3):
                if i != j:
                    d = (B[i]-B[j]) % V
                    cnt[d] = cnt.get(d,0)+1
    return cnt

alltrip = [tuple(sorted(t)) for t in itertools.combinations(range(V),3)]
sol = None
# DFS: ensure 0 is in first block, sorted
def dfs(blocks, used_diff):
    if len(blocks) == 3:
        return list(blocks)
    start = blocks[-1] if blocks else None
    for B in alltrip:
        if blocks and B <= blocks[-1]:
            continue
        if not blocks and 0 not in B:
            continue
        ds = []
        ok = True
        for i in range(3):
            for j in range(3):
                if i != j:
                    d = (B[i]-B[j]) % V
                    if d in used_diff or d in ds:
                        ok = False; break
                    ds.append(d)
            if not ok: break
        if not ok: continue
        r = dfs(blocks+[B], used_diff | set(ds))
        if r: return r
    return None

sol = dfs([], set())
print("base blocks:", sol)
assert sol is not None
blocks = set()
for B in sol:
    for t in range(V):
        blocks.add(tuple(sorted(((B[0]+t)%V, (B[1]+t)%V, (B[2]+t)%V))))
print("num blocks:", len(blocks))
assert len(blocks) == V*(V-1)//6

# build Steiner loop of order 20: elements 0..18 points, 19 = identity
N = 20
E = 19
mul = [[None]*N for _ in range(N)]
for i in range(N):
    mul[E][i] = i; mul[i][E] = i
for i in range(V):
    mul[i][i] = E
for (x,y,z) in blocks:
    mul[x][y]=z; mul[y][x]=z
    mul[y][z]=x; mul[z][y]=x
    mul[x][z]=y; mul[z][x]=y

L = [[mul[i][j] for j in range(N)] for i in range(N)]
# validity check
for r in range(N):
    assert len(set(L[r])) == N
for c in range(N):
    assert len(set(L[r][c] for r in range(N))) == N

cnt = 0
for r1 in range(N):
    for r2 in range(r1+1,N):
        a=L[r1]; b=L[r2]
        for c1 in range(N):
            for c2 in range(c1+1,N):
                if a[c1]==b[c2] and a[c2]==b[c1]:
                    cnt += 1
print("intercalates:", cnt)
with open('/work/solution.txt','w') as f:
    for r in range(N):
        f.write(' '.join(str(x) for x in L[r])+'\n')
print("written")
