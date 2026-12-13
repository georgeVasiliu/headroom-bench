X,Y=7,8
rows={0:[0,1,2],1:[2,3,4,5],2:[5,6,0],3:[0,1,2,3],4:[3,4,5],5:[5,6,0,1],6:[1,2,3],7:[3,4,5,6]}
P=set((x,y) for y,xs in rows.items() for x in xs)
print(len(P))
def nbr(p):
    x,y=p; return {((x+1)%X,y),((x-1)%X,y),(x,(y+1)%Y),(x,(y-1)%Y)}
# check induced path
def check(S,order):
    S=set(S)
    for i,p in enumerate(order):
        for q in nbr(p):
            j=order.index(q) if q in order else -1
            if j>=0:
                if abs(j-i)==1: pass
                else: return False
    return True
order=[(0,0),(1,0),(2,0),(2,1),(3,1),(4,1),(5,1),(5,2),(6,2),(0,2),(0,3),(1,3),(2,3),(3,3),(3,4),(4,4),(5,4),(5,5),(6,5),(0,5),(1,5),(1,6),(2,6),(3,6),(3,7),(4,7),(5,7),(6,7)]
print(set(order)==P, check(P,order))
a,b=order[0],order[-1]
def tr(S,dx,dy): return set(((x+dx)%X,(y+dy)%Y) for x,y in S)
# autocorrelation
good=[]
for dx in range(X):
    for dy in range(Y):
        S=tr(P,dx,dy); I=P&S
        if len(I)==1: good.append((dx,dy,list(I)[0]))
print('delta with |inter|=1:',len(good))
print(good[:20])
