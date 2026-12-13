exec(open('il.py').read().split('def brute')[0])
L=dihedral()
n=20
def cnt_tau(L,r,s):
    pos=[0]*n
    for cc in range(n): pos[L[s][cc]]=cc
    tau=[pos[L[r][cc]] for cc in range(n)]
    c=0;seen=[False]*n
    for cc in range(n):
        if not seen[cc]:
            t=tau[cc]; seen[cc]=True; seen[t]=True
            if t!=cc: c+=1
    return c,tau
def cnt_br(L,r,s):
    c=0
    for c1 in range(n):
        for c2 in range(c1+1,n):
            if L[r][c1]==L[s][c2] and L[r][c2]==L[s][c1]: c+=1
    return c
for r in range(3):
    for s in range(r+1,4):
        print(r,s,cnt_tau(L,r,s)[0],cnt_br(L,r,s),cnt_tau(L,r,s)[1])
