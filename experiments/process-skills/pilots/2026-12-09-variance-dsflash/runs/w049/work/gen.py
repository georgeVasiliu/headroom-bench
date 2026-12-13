N=23
trip=set()
for ax in range(N):
 for ay in range(N):
  for dx in range(-N+1,N):
   for dy in range(-N+1,N):
    if dx==0 and dy==0: continue
    bx=ax+dx; by=ay+dy
    cx=ax+2*dx; cy=ay+2*dy
    if 0<=bx<N and 0<=by<N and 0<=cx<N and 0<=cy<N:
     t=tuple(sorted([(ax,ay),(bx,by),(cx,cy)]))
     trip.add(t)
print(len(trip))
import pickle
pickle.dump(trip,open('/work/trip.pkl','wb'))
