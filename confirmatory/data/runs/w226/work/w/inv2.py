exec(open('inv.py').read().split('res=[]')[0])
out=[]
for p in range(1,9):
    for q in range(1,9):
        for m in (2,3,5,7):
            b,N=search(p,q,m)
            for v in b:
                w=(v[:N]%m).reshape(p,q); c=int(v[N])%m
                if len(set(w.flatten().tolist()))>1:
                    out.append((p,q,m,c,w))
print("nonconstant:",len(out))
for (p,q,m,c,w) in out[:20]:
    print(p,q,m,"c=",c); print(w)
