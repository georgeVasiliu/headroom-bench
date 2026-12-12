from lib import *
# rows (u,w) in Z2^4 x Z2^2, action: A-part x^u, B-part x^w
def perm(u,w):
    return [a^u for a in range(16)]+[16+(b^w) for b in range(4)]
def build(sel):
    return [perm(u,w) for (u,w) in sel]
# choose 20 pairs: u values 0..15 once each with w=u%4 ; plus 4 extra with u=0,1,2,3 and w=(u+1)%4
sel=[(u,u%4) for u in range(16)]+[(u,(u+1)%4) for u in range(4)]
assert len(set(sel))==20
L=build(sel)
print(count(L),check(L))
save(L)
# check distribution
sameU=sum(1 for i in range(20) for j in range(i+1,20) if sel[i][0]==sel[j][0])
sameW=sum(1 for i in range(20) for j in range(i+1,20) if sel[i][1]==sel[j][1])
print("sameU",sameU,"sameW",sameW,"pred",8*(190-sameU)+2*(190-sameW))
