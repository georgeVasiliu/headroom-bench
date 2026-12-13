N=650
def E(x):
    tot=0
    for d in range(1,N+1):
        t=0
        for i in range(d,N+1,d):
            t+=x[i-1]; tot+=t*t
    return tot
def build(rule):
    # rule: dict maps 'even'-> sign, 'odd'-> sign
    x=[0]*(N+1); x[1]=1
    for n in range(2,N+1):
        if n%2==0: x[n]=rule['e']*x[n//2]
        else: x[n]=rule['o']*x[(n+1)//2]
    return x[1:]
for r in [{'e':-1,'o':1},{'e':1,'o':-1},{'e':-1,'o':-1},{'e':1,'o':1}]:
    print(r,E(build(r)))
# generalized: x_{2i}=a*x_i, x_{2i-1}=b*x_i  with a,b in +-1 -> only 4 combos above.
# try x_n = product of (v2 mod something) etc.
# try: x_{2i}=a*x_i, x_{2i-1}=b*x_i is exactly above.
# Now also try recursive with 3: x_{3i}=a*x_i ...
def build2(rules):
    x=[0]*(N+1); x[1]=1; done=[False]*(N+1); done[1]=True
    for n in range(2,N+1):
        if n%2==0: x[n]=rules[2][0]*x[n//2]
        elif n%3==0: x[n]=rules[3][0]*x[n//3]
        else: x[n]=rules[n][0]*x[(n+1)//n if False else 1] if False else 0
    return x
print('---')
# general: greedy automatic: x_n = s_p * x_{ceil(n/p)} for smallest prime p|n? 
def build3(signs):
    # for each n, take smallest prime p dividing n: x_n = signs[p]*x[n//p]  (complete multiplicativity!)
    x=[1]*(N+1)
    for n in range(2,N+1):
        p=2
        while n%p: p+=1
        x[n]=signs.get(p,-1)*x[n//p]
    return x[1:]
print('liouville-like',E(build3({})))
