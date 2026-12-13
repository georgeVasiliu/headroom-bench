s=open('best_c.txt').read().replace('\n','')
x=[0]+[1 if c=='+' else -1 for c in s]
N=650
tot=0
for k in range(0,11):
    # A_k = x_{2^k * i}, i=1..M
    M=N//(2**k)
    if M==0: break
    A=[x[(2**k)*i] for i in range(1,M+1)]
    O=0
    for d in range(1,M+1,2):
        t=0;e=0
        for i in range(d,M+1,d):
            t+=A[i-1]; e+=t*t
        O+=e
    print("level",k,"M",M,"O_k",O,"min",sum(-(-((M//d))//2) for d in range(1,M+1,2)))
    tot+=O
print("total",tot)
