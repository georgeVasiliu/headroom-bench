src=open('shift3.py').read()
exec(src.split('N=47')[0])
print(placements)
# check they tile the torus
cells=set()
for pl in placements:
    for a,b in pl:
        if (a%W,b%H) in cells: print("DUP",a,b)
        cells.add((a%W,b%H))
print(len(cells))
