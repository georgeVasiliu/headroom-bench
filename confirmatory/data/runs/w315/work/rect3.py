exec(open('/work/rect2.py').read().split('for (W,H) in')[0])
ok,nr,np_,nodes,res,pls,W,H=tile(4,7)
print(ok,nr,np_,nodes)
# show placements covering cell 0
H_=7
print([p for p in pls if 0 in p][:10])
