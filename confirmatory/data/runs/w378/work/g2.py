import sys
n=int(sys.argv[1]); m=n//2
def mul(x,y):
    a,i=x; b,j=y
    return ((a+b)%2, ((1 if b==0 else -1)*i + j)%m)
els=[(a,i) for a in range(2) for i in range(m)]
idx={e:k for k,e in enumerate(els)}
L=[[idx[mul(x,y)] for y in els] for x in els]
open(sys.argv[2],'w').write('\n'.join(' '.join(map(str,r)) for r in L)+'\n')
