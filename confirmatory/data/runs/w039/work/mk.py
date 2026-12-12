import sys,random
def table(els,mul):
    idx={e:i for i,e in enumerate(els)}
    return [[idx[mul(a,b)] for b in els] for a in els]
def write(L,p):
    open(p,'w').write('\n'.join(' '.join(map(str,r)) for r in L)+'\n')
# S3 = D_3
els=[(i,j) for i in range(3) for j in range(2)]
write(table(els,lambda u,v:((u[0]+(v[0] if u[1]==0 else -v[0]))%3,(u[1]+v[1])%2)),'S3.txt')
els=[(i,j,k) for i in range(2) for j in range(2) for k in range(2)]
write(table(els,lambda u,v:((u[0]+v[0])%2,(u[1]+v[1])%2,(u[2]+v[2])%2)),'Z222.txt')
# random scramble
def scramble(src,dst,k,seed):
    L=[[int(x) for x in l.split()] for l in open(src) if l.strip()]
    n=len(L); random.seed(seed)
    for _ in range(k):
        r=random.randrange(n); c1,c2=random.sample(range(n),2)
        L[r][c1],L[r][c2]=L[r][c2],L[r][c1]
    write(L,dst)
scramble('D20.txt','scram20.txt',300,1)
