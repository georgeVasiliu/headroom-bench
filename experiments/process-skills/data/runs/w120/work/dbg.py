import sys
P=[tuple(map(int,l.split())) for l in open('solution.txt') if l.strip()]
print(len(P), len(set(P)))
pos={}
for i,v in enumerate(P):
    if v in pos: print("dup",v,pos[v],i)
    pos[v]=i
