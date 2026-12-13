def mul(a,b):
    k,t=a; m,u=b
    if t==0: return ((k+m)%10, u)
    else: return ((k-m)%10, 1-u if u==1 else 1)
E=[(k,t) for t in (0,1) for k in range(10)]
idx={e:i for i,e in enumerate(E)}
L=[[idx[mul(a,b)] for b in E] for a in E]
def score(L,n=20):
    c=0
    for r1 in range(n):
        for r2 in range(r1+1,n):
            pos=[0]*n
            for c2 in range(n): pos[L[r2][c2]]=c2
            for c1 in range(n):
                c2=pos[L[r1][c1]]
                if c2>c1 and L[r2][c1]==L[r1][c2]: c+=1
    return c
print(score(L))
open('/work/s/d20.txt','w').write('\n'.join(' '.join(map(str,row)) for row in L)+'\n')
