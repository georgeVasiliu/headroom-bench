import rect,time,sys
res=[]
for W in range(1,21):
    for H in range(W,26):
        if (W*H)%7: continue
        t=time.time(); s=rect.solve(W,H); dt=time.time()-t
        print(W,H,'OK' if s else 'no',round(dt,2)); sys.stdout.flush()
        if dt>10: print('slow stop'); break
