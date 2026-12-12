import itertools
def cnt(L):
    n=len(L);tot=0
    for r1 in range(n):
        pos=[0]*n
        for c in range(n):pos[L[r1][c]]=c
        for r2 in range(r1+1,n):
            for c in range(n):
                d=pos[L[r2][c]]
                if d>c and pos[L[r2][d]]==c:tot+=1
    return tot
def tab(mul,n):
    return [[mul(i,j) for j in range(n)] for i in range(n)]
n=20
G={}
G['Z20']=lambda i,j:(i+j)%20
def z22z5(i,j):
    a1,c1=divmod(i,5);a2,c2=divmod(j,5)
    return ((a1^a2)*5+(c1+c2)%5)
G['Z22Z5']=z22z5
def d20(i,j):
    i1,j1=i%10,i//10;i2,j2=j%10,j//10
    return ((i1+(i2 if j1==0 else -i2))%10)+10*((j1+j2)%2)
G['D20']=d20
def f20(i,j):
    a1,b1=divmod(i,5);a1+=1;a2,b2=divmod(j,5);a2+=1
    return ((a1*a2%5)-1)*5+(a1*b2+b1)%5
G['F20']=f20
def dic(i,j):
    i1,j1=i%10,i//10;i2,j2=j%10,j//10
    if j1==0:return ((i1+i2)%10)+10*j2
    if j2==0:return ((i1-i2)%10)+10
    return ((i1-i2+5)%10)
G['Dic5']=dic
best=None
for k,m in G.items():
    L=tab(m,n)
    ok=all(sorted(r)==list(range(20)) for r in L) and all(sorted(L[r][c] for r in range(20))==list(range(20)) for c in range(20))
    v=cnt(L)
    print(k,v,ok)
    if ok and (best is None or v>best[1]):best=(L,v)
open('sol_group.txt','w').write('\n'.join(' '.join(map(str,r)) for r in best[0])+'\n')
print('BEST',best[1])
