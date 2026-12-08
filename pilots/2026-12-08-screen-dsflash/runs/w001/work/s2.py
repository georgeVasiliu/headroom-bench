from eval import obj
import itertools, json
pool=[2,3,4,5,6,7,8,9,10,12,14,15,16,18,20,24,25,27,28,30,36,40,48,50,60,64]
res=[]
def consider(T,m):
    A=set()
    for t in T: A.update(t*i for i in range(1,m+1))
    if len(A)==100:
        o=obj(A); res.append((o[0],o,tuple(T),m))
for T in itertools.chain(itertools.combinations(pool,3),itertools.combinations(pool,4)):
    T=(1,)+T
    for m in range(2,80):
        consider(T,m)
res.sort(key=lambda r:r[0])
for r in res[:15]: print(r)
json.dump([[r[0],list(r[1]),list(r[2]),r[3]] for r in res[:30]],open('best2.json','w'))
