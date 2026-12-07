import os,subprocess
T='/tmp/claude-0/-home-claude/bb672557-fb64-58ac-b3c8-b7ea8badf962/scratchpad/bench/tasks'
B={}
B['sumprod']='\n'.join(str(i) for i in range(1,101))
B['intercal']='\n'.join(' '.join(str((r+c)%20) for c in range(20)) for r in range(20))
B['snake']='\n'.join('0 0 %d'%z for z in range(8))
B['sqpack']='0 0 22\n22 0 21\n0 22 20'
B['tricover']='\n'.join(' '.join('0' for c in range(16)) for r in range(31))
B['acorr']='+'*178
B['patcount']=' '.join(str(i) for i in range(1,23))
B['apdisc']='+-'*325
B['polypack']='0 0 0 1 0 2 0 3 1 1 2 0 2 1'
B['dvec']=' '.join(str(i) for i in range(1,34))
for k,v in B.items():
    if k in ('sqpack','patcount'): continue
    open(f'{T}/{k}/baseline.txt','w').write(v+'\n')
    out=subprocess.run(['python3','-B',f'{T}/{k}/verify.py',f'{T}/{k}/baseline.txt'],capture_output=True,text=True).stdout.strip()
    print(k,out)
    assert out.startswith('SCORE ')
    open(f'{T}/{k}/baseline_score.txt','w').write(out.split()[1])
