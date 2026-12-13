N=20
E=[(i,e) for i in range(10) for e in range(2)]
idx={x:i for i,x in enumerate(E)}
def dmul(x,y):
    i,e=x; j,f=y
    return ((i + (j if e==0 else -j))%10, (e+f)%2)
L=[[idx[dmul(E[r],E[c])] for c in range(N)] for r in range(N)]
open('solution.txt','w').write('\n'.join(' '.join(map(str,row)) for row in L)+'\n')
print(open('solution.txt').read()[:200])
