import random
N=650
for seed in range(5):
    random.seed(seed)
    x=[random.choice([-1,1]) for _ in range(N)]
    t=0;E=0
    for i in range(N):
        t+=x[i];E+=t*t
    print(seed,E,t)
