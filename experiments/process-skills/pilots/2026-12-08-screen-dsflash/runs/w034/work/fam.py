from ev import score
best=[]
for b in [2,3,4,5,6,10]:
    for k in range(0,6):
        for L in range(1,101):
            A=sorted({b**i*j for i in range(k+1) for j in range(1,L+1)})
            if len(A)!=100: continue
            if A[-1]>10**9: continue
            s,p=score(A)
            best.append((s+p,s,p,b,k,L))
best.sort()
for x in best[:20]: print(x)
