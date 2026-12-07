# hardening + independent re-computation tests for all 8 verifiers
import subprocess, os, random, itertools, tempfile, sys
T='/tmp/claude-0/-home-claude/bb672557-fb64-58ac-b3c8-b7ea8badf962/scratchpad/bench/tasks'
tmp=tempfile.mkdtemp()
def run(task,content,binary=False):
    fn=os.path.join(tmp,'s.txt')
    with open(fn,'wb') as f: f.write(content if binary else content.encode())
    return subprocess.run(['python3','-B',f'{T}/{task}/verify.py',fn],capture_output=True,text=True).stdout.strip()
fails=0
def expect(task,name,content,want,binary=False):
    global fails
    out=run(task,content,binary)
    ok=out.startswith(want) and out.count('\n')==0
    if not ok: fails+=1
    print('%-9s %-28s %-4s %s'%(task,name,'ok' if ok else 'FAIL',out[:70]))
rnd=random.Random(5)
base={t:open(f'{T}/{t}/baseline.txt').read() for t in ['sumprod','intercal','snake','tricover','acorr','dvec','apdisc','polypack']}
for t,b in base.items():
    expect(t,'baseline',b,'SCORE '+open(f'{T}/{t}/baseline_score.txt').read())
    expect(t,'empty','','INVALID')
    expect(t,'garbage','hello world\n\x00\x01 foo 1e9 nan\n','INVALID')
    expect(t,'binary',bytes(rnd.randrange(256) for _ in range(5000)),'INVALID',binary=True)
    expect(t,'huge','1 '*150000,'INVALID')
    expect(t,'floats',b.replace('1','1.0',1) if '1' in b else '1.0','INVALID')
    expect(t,'negative',(b.replace('1','-1',1) if '1' in b else b.replace('0','-0',1)) if t not in ('acorr','apdisc') else b.replace('+','-1',1),'INVALID')
    out=subprocess.run(['python3','-B',f'{T}/{t}/verify.py'],capture_output=True,text=True).stdout.strip()
    print(t,'noarg',out); fails+=not out.startswith('INVALID')
    out=subprocess.run(['python3','-B',f'{T}/{t}/verify.py','/nonexistent/x'],capture_output=True,text=True).stdout.strip()
    fails+=not out.startswith('INVALID')
# ---- sumprod
A=list(range(1,101))
expect('sumprod','99 lines','\n'.join(map(str,A[:99])),'INVALID')
expect('sumprod','101 lines','\n'.join(map(str,A+[101])),'INVALID')
expect('sumprod','duplicate','\n'.join(map(str,A[:99]+[5])),'INVALID')
expect('sumprod','zero','\n'.join(map(str,[0]+A[1:])),'INVALID')
expect('sumprod','too big','\n'.join(map(str,A[:99]+[10**9+1])),'INVALID')
expect('sumprod','max ok','\n'.join(map(str,A[:99]+[10**9])),'SCORE')
expect('sumprod','two per line','\n'.join(map(str,A[:98]))+'\n99 100','INVALID')
expect('sumprod','leading zeros dup','\n'.join(map(str,A[:99]))+'\n005','INVALID')
expect('sumprod','unicode digits','\n'.join(map(str,A[:99]))+'\n٣','INVALID')
for _ in range(3):
    A=rnd.sample(range(1,5000),100)
    s=len({a+b for a in A for b in A}); p=len({a*b for a in A for b in A})
    expect('sumprod','random recompute','\n'.join(map(str,A)),'SCORE %d'%(10100-s-p))
# ---- intercal
def lat_str(L): return '\n'.join(' '.join(map(str,r)) for r in L)
C=[[(r+c)%20 for c in range(20)] for r in range(20)]
expect('intercal','19 rows',lat_str(C[:19]),'INVALID')
B=[r[:] for r in C]; B[0][0],B[0][1]=B[0][1],B[0][0]
expect('intercal','col violation',lat_str(B),'INVALID')
B=[r[:] for r in C]; B[3][4]=B[3][5]
expect('intercal','row violation',lat_str(B),'INVALID')
B=[r[:] for r in C]; B[3][4]=20
expect('intercal','symbol 20',lat_str(B),'INVALID')
expect('intercal','short row',lat_str([C[0][:19]]+C[1:]),'INVALID')
def brute_ic(L):
    n=len(L); return sum(1 for r1 in range(n) for r2 in range(r1+1,n) for c1 in range(n) for c2 in range(c1+1,n) if L[r1][c1]==L[r2][c2] and L[r1][c2]==L[r2][c1])
for _ in range(3):
    pr=list(range(20)); pc=list(range(20)); ps=list(range(20)); rnd.shuffle(pr); rnd.shuffle(pc); rnd.shuffle(ps)
    L=[[ps[(3*pr[r]+7*pc[c])%20] for c in range(20)] for r in range(20)]
    # break structure with a few random intercalate/row-cycle switches
    for _ in range(30):
        r1,r2=rnd.sample(range(20),2); c=rnd.randrange(20); cyc=[c]
        while True:
            x=L[r2].index(L[r1][cyc[-1]])
            if x==cyc[0]: break
            cyc.append(x)
        for x in cyc: L[r1][x],L[r2][x]=L[r2][x],L[r1][x]
    expect('intercal','random recompute',lat_str(L),'SCORE %d'%brute_ic(L))
fano=open('/tmp/claude-0/-home-claude/bb672557-fb64-58ac-b3c8-b7ea8badf962/scratchpad/.vault_q7/intercal/double20.txt').read()
expect('intercal','doubled order 10',fano,'SCORE 940')
# ---- snake
D=(7,8,9)
def adj(u,v):
    d=[min((a-b)%m,(b-a)%m) for a,b,m in zip(u,v,D)]
    return sorted(d)==[0,0,1]
def brute_snake(P):
    if len(set(P))!=len(P): return None
    for i in range(len(P)):
        for j in range(i+1,len(P)):
            if adj(P[i],P[j])!=(j==i+1): return None
    return len(P)
def ps(P): return '\n'.join('%d %d %d'%p for p in P)
expect('snake','full z cycle (chord)',ps([(0,0,z) for z in range(9)]),'INVALID')
expect('snake','8 of 9',ps([(0,0,z) for z in range(8)]),'SCORE 8')
expect('snake','repeat',ps([(0,0,0),(0,0,1),(0,0,0)]),'INVALID')
expect('snake','jump',ps([(0,0,0),(0,0,2)]),'INVALID')
expect('snake','diag step',ps([(0,0,0),(1,1,0)]),'INVALID')
expect('snake','out of range',ps([(7,0,0)]),'INVALID')
expect('snake','out of range z',ps([(0,0,9)]),'INVALID')
expect('snake','wrap ok',ps([(6,0,0),(0,0,0),(0,7,0),(0,7,8)]),'SCORE 4')
expect('snake','u-turn chord',ps([(0,0,0),(1,0,0),(1,1,0),(0,1,0)]),'INVALID')
expect('snake','single',ps([(3,3,3)]),'SCORE 1')
expect('snake','4 tokens','0 0 0 0','INVALID')
for _ in range(40):
    P=[tuple(rnd.randrange(m) for m in D)]
    for _ in range(rnd.randrange(1,14)):
        u=list(P[-1]); k=rnd.randrange(3); u[k]=(u[k]+rnd.choice((1,-1)))%D[k]; P.append(tuple(u))
    b=brute_snake(P)
    expect('snake','random walk recompute',ps(P),'SCORE %d'%b if b else 'INVALID')
# ---- tricover
def ms(M): return '\n'.join(' '.join(map(str,r)) for r in M)
Z=[[0]*16 for _ in range(31)]
expect('tricover','30 rows',ms(Z[:30]),'INVALID')
expect('tricover','32 rows',ms(Z+[[0]*16]),'INVALID')
expect('tricover','15 cols',ms([r[:15] for r in Z]),'INVALID')
B=[r[:] for r in Z]; B[5][5]=3
expect('tricover','symbol 3',ms(B),'INVALID')
expect('tricover','token 01',ms(Z).replace('0','01',1),'INVALID')
for _ in range(3):
    M=[[rnd.randrange(3) for _ in range(16)] for _ in range(31)]
    cov=set()
    for r in M:
        for i,j,l in itertools.combinations(range(16),3): cov.add((i,j,l,r[i],r[j],r[l]))
    expect('tricover','random recompute',ms(M),'SCORE %d'%len(cov))
# ---- acorr
def en(a):
    n=len(a); return sum(sum(a[i]*a[i+k] for i in range(n-k))**2 for k in range(1,n))
expect('acorr','177','+'*177,'INVALID')
expect('acorr','179','+'*179,'INVALID')
expect('acorr','bad char','+'*177+'1','INVALID')
expect('acorr','whitespace ok',' '.join('+'*178)+'\n\n','SCORE 8498')
expect('acorr','multi-line ok','+'*100+'\n'+'-'*78,'SCORE')
for _ in range(3):
    a=[rnd.choice((1,-1)) for _ in range(178)]
    expect('acorr','random recompute',''.join('+' if v>0 else '-' for v in a),'SCORE %d'%((10**6*178*178)//(2*en(a))))
# ---- apdisc
def en2(x):
    n=len(x); E=0
    for d in range(1,n+1):
        for m in range(1,n//d+1): E+=sum(x[j*d-1] for j in range(1,m+1))**2
    return E
expect('apdisc','649','+'*649,'INVALID')
expect('apdisc','651','+'*651,'INVALID')
expect('apdisc','bad char','+'*649+'x','INVALID')
expect('apdisc','digits','1 -1 '*325,'INVALID')
expect('apdisc','whitespace ok','\n'.join(['+-'*25]*13),'SCORE')
for _ in range(2):
    a=[rnd.choice((1,-1)) for _ in range(650)]
    expect('apdisc','random recompute',''.join('+' if v>0 else '-' for v in a),'SCORE %d'%(10**9//en2(a)))
# ---- dvec
I=list(range(1,34))
expect('dvec','32',' '.join(map(str,I[:32])),'INVALID')
expect('dvec','dup',' '.join(map(str,I[:32]+[3])),'INVALID')
expect('dvec','34 value',' '.join(map(str,I[:32]+[34])),'INVALID')
for _ in range(3):
    p=I[:]; rnd.shuffle(p)
    vec={}
    for i in range(33):
        for j in range(33):
            if i<j: vec[(j-i,p[j]-p[i])]=1
    expect('dvec','random recompute',' '.join(map(str,p)),'SCORE %d'%len(vec))
# ---- polypack
PP=[(0,0),(0,1),(0,2),(0,3),(1,1),(2,0),(2,1)]
def pl(cells): return ' '.join('%d %d'%c for c in cells)
def tr(cells,k,mir,dx,dy):
    c=[(-x,y) for x,y in cells] if mir else list(cells)
    for _ in range(k): c=[(-y,x) for x,y in c]
    mx=min(x for x,y in c); my=min(y for x,y in c)
    return [(x-mx+dx,y-my+dy) for x,y in c]
for k in range(4):
    for mir in (0,1):
        expect('polypack','orientation %d%d'%(k,mir),pl(tr(PP,k,mir,5,7)),'SCORE 1')
expect('polypack','wrong shape (I7)',pl([(0,i) for i in range(7)]),'INVALID')
expect('polypack','wrong shape (near)',pl([(0,0),(0,1),(0,2),(0,3),(1,1),(2,1),(2,2)]),'INVALID')
expect('polypack','6 cells',pl(PP[:6]),'INVALID')
expect('polypack','repeated cell',pl(PP[:6]+[PP[0]]),'INVALID')
expect('polypack','outside',pl(tr(PP,0,0,45,0)),'INVALID')
expect('polypack','flush corner',pl(tr(PP,0,0,44,43)),'SCORE 1')
expect('polypack','overlap',pl(PP)+'\n'+pl(tr(PP,0,0,2,1)),'INVALID')
expect('polypack','two disjoint',pl(PP)+'\n'+pl(tr(PP,0,0,3,0)),'SCORE 2')
expect('polypack','shuffled cell order',pl(PP[::-1]),'SCORE 1')
expect('polypack','disconnected same bbox',pl([(0,0),(0,1),(0,2),(0,3),(2,3),(2,0),(2,1)]),'INVALID')
for _ in range(40):
    L=[tr(PP,rnd.randrange(4),rnd.randrange(2),rnd.randrange(0,12),rnd.randrange(0,12)) for _ in range(rnd.randrange(1,5))]
    allc=[c for p in L for c in p]
    expect('polypack','random recompute','\n'.join(pl(p) for p in L),'SCORE %d'%len(L) if len(set(allc))==len(allc) else 'INVALID')
# small-order sanity: Welch Costas array embedded is not possible at 32; check a known Costas of order 4 logic by formula instead
print('FAILS',fails)
