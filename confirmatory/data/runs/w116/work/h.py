import sys
def cnt(L):
    n=len(L);c=0
    for r1 in range(n):
        a=L[r1]
        for r2 in range(r1+1,n):
            b=L[r2];pi=[0]*n
            for j in range(n):pi[a[j]]=b[j]
            vis=[0]*n
            for i in range(n):
                if not vis[i]:
                    y=i;l=0
                    while not vis[y]:vis[y]=1;l+=1;y=pi[y]
                    if l==2:c+=1
    return c
def rd(p):
    return [list(map(int,l.split())) for l in open(p) if l.split()]
if __name__=="__main__":
    if sys.argv[1]=="c": print(cnt(rd(sys.argv[2])))
    else:
        Q=rd(sys.argv[2]);m=len(Q)
        L=[[2*Q[i//2][j//2]+((i%2)+(j%2))%2 for j in range(2*m)] for i in range(2*m)]
        open('sol_dbl.txt','w').write('\n'.join(' '.join(map(str,r)) for r in L)+'\n')
        print("dbl",cnt(L))
