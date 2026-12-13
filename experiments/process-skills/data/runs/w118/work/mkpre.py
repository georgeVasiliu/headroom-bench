lines=[l.split() for l in open('/work/t714.txt') if l.strip()]
pcs=[[(int(l[2*i]),int(l[2*i+1])) for i in range(7)] for l in lines]
out=[]
for j in range(3):
    for k in range(6):
        for p in pcs: out.append([(x+14*j,y+7*k) for (x,y) in p])
used=set()
for p in out:
    for c in p:
        assert 0<=c[0]<42 and 0<=c[1]<42, c
        assert c not in used
        used.add(c)
print("pieces",len(out),"cells",len(used))
open('/work/pre.txt','w').write(''.join(' '.join('%d %d'%(x,y) for (x,y) in p)+'\n' for p in out))
