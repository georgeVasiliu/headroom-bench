import numpy as np, pickle
n=23
trip=set()
for ex in range(-22,23):
    for ey in range(-22,23):
        if ex==0 and ey==0: continue
        for tx in range(n):
            for ty in range(n):
                ax,ay=tx,ty
                bx,by=tx+ex,ty+ey
                cx,cy=tx+3*ex,ty+3*ey
                if 0<=bx<n and 0<=by<n and 0<=cx<n and 0<=cy<n:
                    trip.add((ax*n+ay,bx*n+by,cx*n+cy))
print(len(trip))
# dedupe: same set possibly from different e? triple {t,t+e,t+3e}: the set determines e? gaps ratio 1:2 -> yes unique
L=[tuple(sorted(t)) for t in trip]
print(len(set(L)))
pickle.dump(sorted(set(L)),open('triples.pkl','wb'))
