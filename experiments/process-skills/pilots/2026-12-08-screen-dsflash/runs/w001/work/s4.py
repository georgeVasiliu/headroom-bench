from eval import obj
import random, time, json
random.seed(4242)
A=json.load(open('best4.json'))
assert len(set(A))==100 and len(A)==100
cur=obj(A); print("start",cur,A[:10],max(A),flush=True)
U=set(range(1,601))
for j in range(0,6):
    for i in range(1,121):
        v=i*(2**j)
        if v<=4000: U.add(v)
U=sorted(U)
t0=time.time(); it=0
best=(cur[0],sorted(A))
while time.time()-t0<1.5:
    it+=1
    idx=random.randrange(100)
    v=random.choice(U)
    if v in A: continue
    old=A[idx]; A[idx]=v
    if len(set(A))<100:
        A[idx]=old; continue
    o=obj(A)[0]
    if o<cur[0]:
        cur=(o,)+cur[1:]
        if o<best[0]:
            best=(o,sorted(A))
            open('solution.txt','w').write("\n".join(map(str,best[1]))+"\n")
            print("improve",o,round(time.time()-t0,2),flush=True)
    else:
        A[idx]=old
print("iters",it,"best",best[0])
json.dump(best[1],open('best4.json','w'))
print(sorted(best[1]))
