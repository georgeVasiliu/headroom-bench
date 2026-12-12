exec(open('small.py').read().split('for n in')[0])
R=enum_reduced(6)
best=-1;bs=None
for L in R:
    c=count_inter(L,6)
    if c>best: best=c; bs=L
print(best)
for r in bs: print(r)
