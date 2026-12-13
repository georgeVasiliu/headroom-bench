exec(open('rect.py').read().split('for (W,H)')[0])
res=[]
for W in range(2,13):
    for H in range(W,13):
        if (W*H)%7: continue
        sols,pl,cells=tile(W,H,limit=1)
        res.append((W,H,len(sols)))
print(res)
