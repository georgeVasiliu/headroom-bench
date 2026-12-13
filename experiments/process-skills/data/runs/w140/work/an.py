import sys
s=open('sol_a.txt').read().replace('\n','')
x=[1 if c=='+' else -1 for c in s]
print(len(x))
# prefix sums for d=1
t=0;P=[0]
for v in x: t+=v;P.append(t)
print("d=1 max|P|",max(abs(p) for p in P), "sumsq",sum(p*p for p in P))
# per-d contribution
for d in [1,2,3,4,5,6,7,8,10,12,16,20,25,32,50,64,100,128,256]:
    M=650//d;t=0;e=0;mx=0
    for i in range(1,M+1):
        t+=x[i*d-1];e+=t*t;mx=max(mx,abs(t))
    print(d,M,e,mx)
# total per d
tot=[]
for d in range(1,651):
    M=650//d;t=0;e=0
    for i in range(1,M+1):
        t+=x[i*d-1];e+=t*t
    tot.append((e,d))
tot.sort(reverse=True)
print("top contributors",tot[:15])
print("sum",sum(e for e,d in tot))
# periodicity check: best period p
best=[]
for p in range(1,200):
    match=sum(1 for i in range(0,650-p) if x[i]==x[i+p])
    best.append((match/(650-p),p))
best.sort(reverse=True)
print("periodicity top",best[:6])
# block sums of length 5
print("blocks of 10:",[sum(x[i:i+10]) for i in range(0,650,10)])
