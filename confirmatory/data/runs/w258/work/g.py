import sys
n=int(sys.argv[1]); kind=sys.argv[2]; out=sys.argv[3]
if kind=='cyc': L=[[(r+c)%n for c in range(n)] for r in range(n)]
elif kind=='dih':
    m=n//2
    def mul(a,b):
        ia,sa=a; ib,sb=b
        if sa==0 and sb==0: return ((ia+ib)%m,0)
        if sa==0 and sb==1: return ((ia+ib)%m,1)
        if sa==1 and sb==0: return ((ia-ib)%m,1)
        return ((ia-ib)%m,0)
    def idx(e): return e[0] if e[1]==0 else m+e[0]
    def el(k): return (k%m,0) if k<m else (k-m,1)
    L=[[idx(mul(el(r),el(c))) for c in range(n)] for r in range(n)]
open(out,'w').write('\n'.join(' '.join(map(str,r)) for r in L)+'\n')
