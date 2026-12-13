import numpy as np
A=np.load('A.npy'); N=650
def Ev(x):
    x=np.asarray(x,float); return int(round(x@A@x))
i=np.arange(1,N+1)
# Legendre symbols
def leg(n,p):
    r=pow(int(n)%p,(p-1)//2,p)
    return 1 if r==1 else (-1 if r==p-1 else 0)
best=(10**9,None)
for p in [653,659,661,673,677,683,691,701,709,719,727,733,739,743,751,757,761,769,773,787,797,809,811,821,823,827,829,839,853,857,859,863,877,881,883,887,907,911,919,929,937,941,947,953,967,971,977,983,991,997,1009,1013,1019,1021]:
    x=[leg(n,p) for n in i]
    if 0 in x: continue
    e=Ev(x)
    if e<best[0]: best=(e,p)
print("best legendre",best)
# alphas Beatty
import math
for a in [math.sqrt(2),math.sqrt(3),math.sqrt(5),(1+math.sqrt(5))/2,math.pi,math.e,math.sqrt(7),math.sqrt(10),2.5,3.3]:
    for off in [0.0,0.25,0.5,0.75]:
        x=[1 if int(math.floor((n+off)*a))%2==0 else -1 for n in i]
        e=Ev(x)
        if e<30000: print("beatty",a,off,e)
# rudin-shapiro
def rs(n):
    # (-1)^{number of '11' occurrences overlapping}
    b=bin(n)[2:]; return -1 if sum(1 for k in range(len(b)-1) if b[k:k+2]=='11')%2 else 1
for c in range(4):
    print("rudinshapiro off",c,Ev([rs(n+c) for n in i]))
# paperfolding
def pf(n):
    # regular paperfolding: 1 if v2(n+1) even...
    pass
for c in range(4):
    x=[1 if ((n+c)&(-(n+c))).bit_length()%2==1 else -1 for n in i]
    print("pf2",c,Ev(x))
