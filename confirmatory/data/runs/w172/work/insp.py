import sys
N=650
def read(f):
    s=''.join(c for c in open(f).read() if c in '+-')
    return [0]+[1 if c=='+' else -1 for c in s]
x=read(sys.argv[1])
Ts=[]
for d in range(1,N+1):
    t=0; T=0
    for i in range(d,N+1,d):
        t+=x[i]; T+=t*t
    Ts.append((T,d,N//d))
print('E',sum(t for t,_,_ in Ts))
Ts.sort(reverse=True)
print('top contributors (T_d, d, M):')
for t,d,M in Ts[:20]: print(' ',t,d,M, 'LB',-(-M//2))
print('sum of LBs', sum(-(-M//2) for _,d,M in Ts))
# print sequence grouped
print(''.join('+' if v>0 else '-' for v in x[1:]))
