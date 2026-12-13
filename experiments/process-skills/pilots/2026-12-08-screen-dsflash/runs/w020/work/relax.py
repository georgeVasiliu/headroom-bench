import math
best=(0,None)
for k in range(1,12):
    m=23-k
    for a in range(-21,22,2):
        for b in range(-21,22,2):
            for c in range(-21,22,2):
                if (22-a)<=0 or (22-b)<=0: continue
                A11=22-a+a*k; A22=22-b+b*m
                if A11<=0 or A22<=0: continue
                B2=c*math.sqrt(k*m)
                d2=A11*A22-B2*B2
                if d2<=0: continue
                val=(k-1)*math.log(22-a)+(m-1)*math.log(22-b)+math.log(d2)
                if val>best[0]: best=(val,(k,a,b,c))
print("log det G max=%.4f  detM<=%.4e  params %s"%(best[0],math.exp(best[0]/2),best[1]))
# also single uniform structure (a=b=c odd)
for a in range(-19,22,2):
    if 22-a<=0: continue
    A11=22-a+a*23
    if A11<=0: continue
    val=22*math.log(22-a)+math.log(A11)
    print("uniform a=%d detM=%.3e"%(a,math.exp(val/2)))
