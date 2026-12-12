import random
N=650
def energy(x):  # x 1-indexed list len N+1
    E=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i]
            E+=t*t
    return E
def show(name,x): print(name, energy(x), 10**9//energy(x))
# bound
b=sum(-(-(N//d)//2) for d in range(1,N+1))
print("lower bound", b, "score", 10**9//b)
# random
random.seed(1)
es=[energy([0]+[random.choice([1,-1]) for _ in range(N)]) for _ in range(20)]
print("random avg", sum(es)/len(es), min(es), max(es))
# alternating
show("alt",[0]+[1 if i%2 else -1 for i in range(1,N+1)])
# liouville
lam=[0]*(N+1)
spf=list(range(N+1))
for p in range(2,N+1):
    if spf[p]==p:
        for q in range(p,N+1,p): spf[q]=p
def Omega(n):
    c=0
    while n>1:
        n//=spf[n]; c+=1
    return c
li=[0]+[(-1)**Omega(i) for i in range(1,N+1)]
show("liouville",li)
# thue morse
tm=[0]+[(-1)**(bin(i).count('1')%2) for i in range(1,N+1)]
show("thue-morse",tm)
# check liouville property
print("liouville prefix sums sample", [sum(li[1:m+1]) for m in range(0,40,4)])
