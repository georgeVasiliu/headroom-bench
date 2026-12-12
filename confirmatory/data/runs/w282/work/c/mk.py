el=[(i,k) for k in (0,1) for i in range(10)]
def dmul(a,b):
    i,k=a;j,l=b
    return ((i+j)%10,l) if k==0 else ((i-j)%10,1-l)
idx={e:i for i,e in enumerate(el)}
D=[[idx[dmul(a,b)] for b in el] for a in el]
open('/work/solution.txt','w').write('\n'.join(' '.join(map(str,r)) for r in D)+'\n')
