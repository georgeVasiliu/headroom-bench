from fast import score
import json
res=[]
def cnt(J,M):
    c=0
    for j in range(1,min(J,M)+1,2):
        c+=(M//j).bit_length()
    return c
for J in range(1,400):
    lo,hi=1,100000
    if cnt(J,hi)<100: continue
    while lo<hi:
        mid=(lo+hi)//2
        if cnt(J,mid)>=100: hi=mid
        else: lo=mid+1
    if cnt(J,lo)!=100: continue
    M=lo
    A=[n for n in range(1,M+1) if (n//(n&-n))<=J]
    if len(A)!=100: continue
    s,p=score(A)
    res.append((s+p,s,p,J,M))
res.sort()
print(len(res))
for r in res[:15]: print(r)
json.dump([[r[3],r[4]] for r in res[:40]],open('cand1.json','w'))
