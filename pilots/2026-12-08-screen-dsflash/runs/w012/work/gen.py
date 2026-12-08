q=37
# Welch W1: f(i)=g^(i-1) mod q for i=1..q-1 ; g=2 primitive root mod 37
g=2
f=[pow(g,i,q) for i in range(q-1)]  # i=0..35 -> values in 1..36
pts=list(zip(range(1,q),f))  # 1-indexed rows
print("orig perm:", f)
def costas_score(perm):
    n=len(perm)
    s=set()
    for i in range(n):
        for j in range(i+1,n):
            s.add((j-i,perm[j]-perm[i]))
    return len(s), n*(n-1)//2
print(costas_score(f))
