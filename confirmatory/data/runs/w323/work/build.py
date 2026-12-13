import sys
sys.setrecursionlimit(100000)
P=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def orients():
    s=set(); cur=list(P)
    for _ in range(4):
        cur=[(y,-x) for x,y in cur]
        for refl in (False,True):
            q=[(-x,y) for x,y in cur] if refl else cur[:]
            mx=min(c[0] for c in q); my=min(c[1] for c in q)
            s.add(tuple(sorted((x-mx,y-my) for x,y in q)))
    return sorted(s)
OR=orients()

def tile(W,H,holes=0):
    N=W*H
    bycell=[[] for _ in range(N)]
    for o in OR:
        w=max(c[0] for c in o); h=max(c[1] for c in o)
        for dx in range(W-w+1):
            for dy in range(H-h+1):
                cells=[(dx+x,dy+y) for (x,y) in o]
                m=0
                for (x,y) in cells: m|=1<<(y*W+x)
                for (x,y) in cells: bycell[y*W+x].append((m,cells))
    best=[-1,None]
    def dfs(used,cnt,sol,hl):
        rem=N-used.bit_count()
        if cnt+rem//7<=best[0]: return
        if rem==0 or rem<=hl:
            best[0]=cnt; best[1]=list(sol); return
        i=0
        while used>>i&1: i+=1
        for (m,cells) in bycell[i]:
            if m&used==0:
                sol.append(cells); dfs(used|m,cnt+1,sol,hl); sol.pop()
        if hl>0:
            dfs(used|(1<<i),cnt,sol,hl-1)
    dfs(0,0,[],holes)
    return best

pieces=[]
def place(block,ox,oy):
    for cells in block:
        pieces.append([(x+ox,y+oy) for (x,y) in cells])

b75=tile(7,5,0); b72=tile(7,2,0); b37=tile(3,7,0)
print("7x5",b75[0],"7x2",b72[0],"3x7",b37[0])
# Region A: x in [0,35): 5 strips of width 7; 9 blocks of 7x5 (y 0..44) + 1 block of 7x2 (y=45)
for s in range(5):
    ox=7*s
    for k in range(9): place(b75[1],ox,5*k)
    place(b72[1],ox,45)
# Region B: x in [35,47), y in [0,42): 4x6 blocks of 3x7
for s in range(4):
    ox=35+3*s
    for k in range(6): place(b37[1],ox,7*k)
# Region C: x in [35,47), y in [42,47): 12x5 with 4 holes
b125=tile(12,5,4)
print("12x5 holes4 ->",b125[0])
place(b125[1],35,42)
print("total pieces",len(pieces))
with open('solution.txt','w') as f:
    for cells in pieces:
        f.write(' '.join('%d %d'%(x,y) for (x,y) in cells)+'\n')
