import random, statistics
def mk(seed):
    random.seed(seed)
    n=177
    B=[random.choice([1,-1]) for _ in range(89)]
    b=[0]*177
    for i in range(89):
        b[i]=B[i]; b[176-i]=((-1)**i)*B[i]
    return b
def C(x,k): return sum(x[i]*x[i+k] for i in range(len(x)-k))
for s in range(3):
    b=mk(s)
    ev=[C(b,k) for k in range(2,177,2)]
    print("even C:",ev[:12],"...")
    print("sumsq even:",sum(x*x for x in ev), "mean abs", statistics.mean(abs(x) for x in ev))
    print("expected if random:", sum(177-k for k in range(2,177,2)))
