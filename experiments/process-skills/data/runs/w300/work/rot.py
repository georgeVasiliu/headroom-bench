import math
N=650
def E(x):
    tot=0
    for d in range(1,N+1):
        s=0
        for i in range(d,N+1,d):
            s+=x[i]
            tot+=s*s
    return tot
def rot(alpha,beta):
    return [0]+[1 if (i*alpha+beta)%1 < 0.5 else -1 for i in range(1,N+1)]
best=(10**9,None)
for alpha in [math.sqrt(2)-1, (math.sqrt(5)-1)/2, math.sqrt(3)-1, math.sqrt(5)-2, math.sqrt(7)-2, math.sqrt(6)-2, math.sqrt(10)-3, math.sqrt(11)-3, math.sqrt(13)-3, math.sqrt(17)-4]:
  for beta in [0,0.13,0.25,0.31,0.4]:
    x=rot(alpha,beta); e=E(x)
    if e<best[0]: best=(e,(alpha,beta))
    print("%.6f %.3f -> %d"%(alpha,beta,e))
print("best",best)
