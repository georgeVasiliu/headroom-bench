from tile import solve
res=[]
for W in range(2,22):
    for H in range(2,22):
        if W*H%7: continue
        s=solve(W,H,1)
        if s: res.append((W,H))
print(res)
