import random
random.seed(3)
n=177
B=[random.choice([1,-1]) for _ in range(89)]
b=[0]*177
for i in range(89):
    b[i]=B[i]
    b[176-i]=((-1)**i)*B[i]
a=b+[1]
def C(x,k): return sum(x[i]*x[i+k] for i in range(len(x)-k))
E=sum(C(a,k)**2 for k in range(1,178))
print("odd C:", [C(a,k) for k in range(1,178,2)][:10], "all abs1:", all(abs(C(a,k))==1 for k in range(1,178,2)))
print("E =",E, " random E approx", sum(178-k for k in range(1,178)))
# skew-symmetric b: check odd C of b are 0
print("b odd C zero:", all(C(b,k)==0 for k in range(1,177,2)))
