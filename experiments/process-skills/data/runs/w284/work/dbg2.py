import random
def S(a,m): return a[m] if 0<=m<len(a) else 0
random.seed(1)
N=8
a=[random.choice([1,-1]) for _ in range(N)]
j=0
print("a",a,"j",j)
def W(a,N): return [sum((S(a,i-k)+S(a,i+k))**2 for k in range(1,N)) for i in range(N)]
b=a[:]; b[j]=-a[j]
print("W0",W(a,N)); print("W1",W(b,N))
for i in [1,2]:
    d=abs(i-j)
    print("i",i,"d",d,"u_d old",S(a,i-d)+S(a,i+d),"new",S(b,i-d)+S(b,i+d),"W0",W(a,N)[i],"W1",W(b,N)[i])
