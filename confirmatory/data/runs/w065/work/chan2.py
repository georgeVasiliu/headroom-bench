s=open('best_c.txt').read().replace('\n','')
x=[0]+[1 if c=='+' else -1 for c in s]
N=650
def F(z):
    L=len(z); e=0; t2=1
    while t2<=L:
        t=0
        for i in range(t2,L+1,t2):
            t+=z[i-1]; e+=t*t
        t2*=2
    return e
rows=[]
tot=0
for q in range(1,N+1,2):
    L=N//q
    z=[x[q*i] for i in range(1,L+1)]
    f=F(z); tot+=f
    rows.append((f/L, q, L, f))
print("total",tot)
rows.sort(reverse=True)
print("worst chains (ratio F/L):")
for r in rows[:20]: print("  ratio %.2f q=%d L=%d F=%d"%r)
print("best chains:")
for r in rows[-5:]: print("  ratio %.2f q=%d L=%d F=%d"%r)
# also level breakdown for q=1
z=[x[i] for i in range(1,N+1)]
t2=1
while t2<=len(z):
    t=0;e=0
    for i in range(t2,len(z)+1,t2):
        t+=z[i-1];e+=t*t
    print("q=1 level",t2,"energy",e,"count",len(z)//t2)
    t2*=2
