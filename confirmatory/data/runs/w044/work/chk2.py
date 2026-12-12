import random
N=650
random.seed(1)
x=[random.choice([-1,1]) for _ in range(N)]
t=0;E=0
for i in range(N):
    t+=x[i];E+=t*t
print("d=1 contrib",E)
tot=0
for d in range(1,20):
    t=0;e=0
    for i in range(d-1,N,d):
        t+=x[i];e+=t*t
    print(d,e)
