import sys, os, subprocess, ctypes, time
W = os.path.dirname(os.path.abspath(__file__))
SRC = r'''
#include <stdint.h>
#include <string.h>
#include <time.h>
#define N 178
static uint64_t s[2];
static inline uint64_t rnd(void){uint64_t s1=s[0],s0=s[1];s[0]=s0;s1^=s1<<23;s[1]=s1^s0^(s1>>17)^(s0>>26);return s[1]+s0;}
static int b[3*N]; static int C[N];
static long energy(void){long E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=b[N+i]*b[N+i+k];C[k]=c;E+=(long)c*c;}return E;}
long run(signed char*best,double secs,uint64_t seed,int stall,int tmin,int tmax,int pbest,long*steps_out){
  s[0]=seed*0x9E3779B97F4A7C15ULL+1;s[1]=seed^0xD1B54A32D192ED03ULL;for(int i=0;i<20;i++)rnd();
  memset(b,0,sizeof b);
  for(int i=0;i<N;i++)b[N+i]=best[i];
  long bestE=energy();
  clock_t t0=clock();long steps=0;long tabu[N];
  int first=1;
  for(;;){
    /* start */
    if(first){first=0;}
    else if((int)(rnd()%100)<pbest){for(int i=0;i<N;i++)b[N+i]=best[i];int nf=8+rnd()%40;for(int j=0;j<nf;j++){int i=rnd()%N;b[N+i]=-b[N+i];}}
    else {for(int i=0;i<N;i++)b[N+i]=(rnd()&1)?1:-1;}
    long E=energy();long epBest=E;long since=0;long it=0;
    for(int i=0;i<N;i++)tabu[i]=0;
    while(since<stall){
      if((steps&255)==0){if((double)(clock()-t0)/CLOCKS_PER_SEC>=secs){*steps_out=steps;return bestE;}}
      steps++;it++;
      long bE=1L<<60;int bi=-1;int nt=0;
      for(int i=0;i<N;i++){
        int ai=-2*b[N+i];int*p=b+N+i;long e=0;
        for(int k=1;k<N;k++){int c=C[k]+ai*(p[k]+p[-k]);e+=c*c;}
        if(tabu[i]>it && e>=bestE && e>=epBest)continue;
        if(e<bE){bE=e;bi=i;nt=1;}
        else if(e==bE){nt++;if(rnd()%nt==0)bi=i;}
      }
      if(bi<0){since++;continue;}
      {int i=bi;int ai=-2*b[N+i];int*p=b+N+i;for(int k=1;k<N;k++)C[k]+=ai*(p[k]+p[-k]);b[N+i]=-b[N+i];}
      E=bE;tabu[bi]=it+tmin+rnd()%(tmax-tmin+1);
      if(E<epBest){epBest=E;since=0;}else since++;
      if(E<bestE){bestE=E;for(int i=0;i<N;i++)best[i]=b[N+i];}
    }
  }
}
'''
so = os.path.join(W, 'ts.so')
if not os.path.exists(so):
    open(os.path.join(W, 'ts.c'), 'w').write(SRC)
    env = dict(os.environ, TMPDIR=W)
    r = subprocess.run(['gcc', '-O3', '-march=native', '-shared', '-fPIC', '-o', so, os.path.join(W, 'ts.c')], env=env, capture_output=True, text=True)
    print('gcc', r.returncode, r.stderr[:500])
lib = ctypes.CDLL(so)
lib.run.restype = ctypes.c_long
lib.run.argtypes = [ctypes.c_char_p, ctypes.c_double, ctypes.c_uint64, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_long)]
secs = float(sys.argv[1]); seed = int(sys.argv[2]); stall = int(sys.argv[3]); tmin = int(sys.argv[4]); tmax = int(sys.argv[5]); pbest = int(sys.argv[6])
out = sys.argv[7]; chunk = float(sys.argv[8]) if len(sys.argv) > 8 else 10.0
N = 178
def energy(a):
    return sum(sum(a[i]*a[i+k] for i in range(N-k))**2 for k in range(1, N))
# start from file `out` if it exists, else random
import random
random.seed(seed)
if os.path.exists(out):
    t = ''.join(open(out).read().split()); a = [1 if c == '+' else -1 for c in t]
else:
    a = [random.choice((1, -1)) for _ in range(N)]
bestE = energy(a)
buf = ctypes.create_string_buffer(bytes([x & 255 for x in a]), N)
done = 0.0; c = 0
while done < secs - 1e-9:
    d = min(chunk, secs - done)
    st = ctypes.c_long(0)
    E = lib.run(buf, d, seed * 1000 + c, stall, tmin, tmax, pbest, ctypes.byref(st))
    done += d; c += 1
    if E < bestE:
        bestE = E
        a = [x if x < 128 else x - 256 for x in buf.raw[:N]]
        assert energy(a) == E
        tmp = out + '.tmp'
        open(tmp, 'w').write(''.join('+' if x == 1 else '-' for x in a) + '\n')
        os.replace(tmp, out)
    print('t=%.0f E=%d MF=%.4f steps=%d' % (done, bestE, N*N/2/bestE, st.value), flush=True)
