from eval import obj
import random, time, json
random.seed(12345)
A=set()
for t in (1,2,4,8):
    for i in range(1,41): A.add(t*i)
A=sorted(A)
assert len(A)==100
open('solution.txt','w').write("\n".join(map(str,A))+"\n")
cur=obj(A)[0]; best=(cur,list(A))
print("start",cur,flush=True)
U=set(range(1,401))
for j in range(0,5):
    for i in range(1,101):
        v=i*(2**j)
        if v<=3000: U.add(v)
U=sorted(U)
t0=time.time(); it=0
while time.time()-t0<19:
    it+=1
    idx=random.randrange(100)
    v=random.choice(U)
    if v in A: continue
    old=A[idx]
    A[idx]=v
    if len(set(A))<100:
        A[idx]=old; continue
    o=obj(A)[0]
    T=max(1.0,8.0*(1-(time.time()-t0)/19))
    if o<cur or random.random()<0.02*T/8:
        cur=o
        if o<best[0]:
            best=(o,sorted(A))
            open('solution.txt','w').write("\n".join(map(str,best[1]))+"\n")
            print("improve",o,round(time.time()-t0,1),flush=True)
    else:
        A[idx]=old
print("iters",it,"best",best[0])
json.dump(best[1],open('best3.json','w'))
