exec(open('/work/explore.py').read().split('for (W,H) in')[0])
import itertools
res=[]
for W in range(1,17):
    for H in range(1,17):
        if (W*H)%7: continue
        sols,pl=tile(W,H,1)
        print(W,H,'YES' if sols else 'no')
