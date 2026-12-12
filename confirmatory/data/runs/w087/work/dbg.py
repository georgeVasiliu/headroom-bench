exec(open('shift2.py').read().split('sol=solve(7,14)')[0])
sol=solve(7,14)
W,H=7,14
for i,cells in enumerate(sol):
    print(i,sorted(cells))
