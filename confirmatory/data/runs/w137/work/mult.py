N=650
s=''.join(c for c in open('/work/solution.txt').read() if c in '+-')
x=[0]+[1 if c=='+' else -1 for c in s]
tot=0;good=0
for i in range(1,N+1):
    for d in range(1,N//i+1):
        tot+=1
        if x[i*d]==x[i]*x[d]: good+=1
print("multiplicative agreement",good,tot,good/tot)
# if multiplicative: T_d(m)=x(d)T_1(m)
T=[0]*(N+1)
t=0
for m in range(1,N+1):
    t+=x[m]; T[m]=t
print("E1",sum(v*v for v in T[1:]))
ideal=sum(sum(T[m]*T[m] for m in range(1,N//d+1)) for d in range(1,N+1))
print("ideal-if-mult",ideal)
