from eval import obj
def show(name,A):
    A=sorted(set(A))
    if len(A)<100:
        print(name,"size",len(A),"skip"); return
    if len(A)>100:
        print(name,"size",len(A),"TOOBIG"); return
    print(name, obj(A))
LIM=10**9
# fam: i*d^j
for d in [2,3,4,5,6]:
    for m in range(2,40):
        for K in range(1,12):
            A=[i*d**j for i in range(1,m+1) for j in range(K+1) if i*d**j<=LIM]
            A=set(A)
            if len(A)==100:
                show("i*%d^j m=%d K=%d"%(d,m,K),A)
# table products
for p in range(2,20):
    for q in range(2,20):
        A=set(i*j for i in range(1,p+1) for j in range(1,q+1))
        if len(A)==100: show("table %dx%d"%(p,q),A)
