def ev(A):
    A=list(A); s=set(); p=set()
    for i in range(len(A)):
        ai=A[i]
        for j in range(i,len(A)):
            s.add(ai+A[j]); p.add(ai*A[j])
    return len(s),len(p)
def show(name,A):
    A=sorted(set(A))
    if len(A)!=100 or max(A)>10**9: 
        print(name,"skip",len(A), max(A) if A else 0); return
    s,p=ev(A); print(name,"sum",s,"prod",p,"tot",s+p, "score",10100-s-p)
for k in range(1,13):
    if 100%k: continue
    m=2*(100//k)-1   # odds 1..m count 100/k
    A=[(2**i)*o for i in range(k) for o in range(1,m+1,2)]
    show("2^i*odd k=%d m=%d"%(k,m),A)
# same with prime 3: A = 3^i * m, m not div by 3
for k in range(1,6):
    if 100%k: continue
    cnt=100//k
    ms=[x for x in range(1,10000) if x%3]
    ms=ms[:cnt]
    A=[(3**i)*o for i in range(k) for o in ms if 3**i*o<=10**9]
    show("3^i*m k=%d"%k,A)
