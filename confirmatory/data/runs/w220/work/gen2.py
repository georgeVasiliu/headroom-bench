import sys
sys.path.insert(0,'.')
exec(open('gen.py').read().split('D20=')[0])
def cyc(n): return [[(i+j)%n for j in range(n)] for i in range(n)]
def write(L,name):
    open(name,'w').write('\n'.join(' '.join(map(str,r)) for r in L)+'\n')
for n in (6,8,10,12):
    write(dihedral(n//2),'d%d.txt'%n)
    write(cyc(n),'c%d.txt'%n)
    print(n,'D',score(dihedral(n//2)),'Z',score(cyc(n)))
