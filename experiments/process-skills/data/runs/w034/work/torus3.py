exec(open('torus.py').read().split('for W in')[0])
r=solve(7,14,timeout=20)
for m in r:
    cells=[(i%7,i//7) for i in range(98) if m>>i&1]
    print(sorted(cells))
# make ascii grid
grid=[['.' for _ in range(14)] for _ in range(7)]
for k,m in enumerate(r):
    ch="0123456789abcdef"[k]
    for i in range(98):
        if m>>i&1: grid[i//7][i%7]=ch
for row in grid: print(''.join(row))
