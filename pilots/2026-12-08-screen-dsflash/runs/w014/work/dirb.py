from math import gcd
g={1:1,2:2,3:3,4:3,5:3,6:4,7:4,8:4,9:5,10:6,11:7,12:7,13:7,14:7,15:7,16:8,17:9,18:9,19:9,20:9,21:9,22:10,23:10}
N=23
res=[]
for a in range(0,N):
    for b in range(-(N-1),N):
        if a==0 and b<=0: continue
        if gcd(a,abs(b))!=1: continue
        # group points by orbit: canonical = point not having predecessor
        seen=set(); lines=[]
        for x in range(N):
            for y in range(N):
                if (x,y) in seen: continue
                # walk back
                px,py=x,y
                while True:
                    nx,ny=px-a,py-b
                    if 0<=nx<N and 0<=ny<N: px,py=nx,ny
                    else: break
                ln=[]
                cx,cy=px,py
                while 0<=cx<N and 0<=cy<N:
                    ln.append((cx,cy)); seen.add((cx,cy)); cx+=a; cy+=b
                lines.append(len(ln))
        bound=sum(g[L] for L in lines)
        res.append((bound,(a,b),len(lines),sortlen:=sorted(lines)))
res.sort()
for r in res[:12]: print(r[0],r[1],"nlines",r[2],"lengths",r[3][-6:], r[3][:4])
