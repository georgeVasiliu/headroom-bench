from eval import obj
import itertools
A0=sorted(set(i*5**j for i in range(1,39) for j in range(3)))
print("base",len(A0),obj(A0))
open('solution.txt','w').write("\n".join(map(str,A0))+"\n")
pool=[2,3,4,5,6,8,9,10,12,15,16,18,20,24,25,27,30,36,50]
Tsets=[(1,)]+[(1,x) for x in pool]+[(1,x,y) for x,y in itertools.combinations(pool,2)]
res=[]
for T in Tsets:
    for m in range(2,70):
        A=set()
        for t in T: A.update(t*i for i in range(1,m+1))
        if len(A)==100:
            o=obj(A); res.append((o[0],o,T,m))
res.sort(key=lambda r:r[0])
for r in res[:10]: print(r)
import json
json.dump([[r[0],list(r[1]),list(r[2]),r[3]] for r in res[:20]],open('best1.json','w'))
