exec(open('/work/snake2.py').read().split('def main()')[0])
import random,time
rng=random.Random(1)
ls=[]
t0=time.time()
for i in range(30):
    st=S(); st.push_back(rng.randrange(N)); extend(st,rng,noise=1.0); ls.append(st.length())
print(sorted(ls), time.time()-t0)
