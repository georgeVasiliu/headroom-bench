import sys, os, subprocess, ctypes, random
W = os.path.dirname(os.path.abspath(__file__))
SRC = r'''
#include <stdint.h>
#include <string.h>
#include <time.h>
#define M 200
#define T 178
static uint64_t s[2];
static inline uint64_t rnd(void){uint64_t s1=s[0],s0=s[1];s[0]=s0;s1^=s1<<23;s[1]=s1^s0^(s1>>17)^(s0>>26);return s[1]+s0;}
static int b[3*M]; static int C[M]; static int n, m;
static long energy(void){long E=0;for(int k=1;k<n;k++){int c=0;for(int i=0;i<n-k;i++)c+=b[M+i]*b[M+i+k];C[k]=c;E+=(long)c*c;}return E;}
static void mirror(void){for(int d=1;d<=m;d++)b[M+m+d]=((d&1)?-1:1)*b[M+m-d];}
static void derived(signed char*dbest,long*dE){
  if(n==T+1){long e=0;int z=b[M+n-1];for(int k=1;k<n;k++){int c=C[k]-b[M+n-1-k]*z;e+=c*c;}
    if(e<*dE){*dE=e;for(int i=0;i<T;i++)dbest[i]=b[M+i];}}
  else if(n==T-1){for(int sg=-1;sg<=1;sg+=2){long e=1;for(int k=1;k<n;k++){int c=C[k]+sg*b[M+n-k];e+=c*c;}
    if(e<*dE){*dE=e;for(int i=0;i<n;i++)dbest[i]=b[M+i];dbest[n]=sg;}}}
}
long run2(signed char*best,int nn,signed char*dbest,long*dE,double secs,uint64_t seed,int stall,int tmin,int tmax,int pbest,long*steps_out){
  n=nn;m=(n-1)/2;
  s[0]=seed*0x9E3779B97F4A7C15ULL+1;s[1]=seed^0xD1B54A32D192ED03ULL;for(int i=0;i<20;i++)rnd();
  memset(b,0,sizeof b);
  for(int i=0;i<n;i++)b[M+i]=best[i];
  long bestE=energy();
  clock_t t0=clock();long steps=0;long tabu[M];
  int first=1;
  for(;;){
    if(first){first=0;}
    else if((int)(rnd()%100)<pbest){for(int i=0;i<n;i++)b[M+i]=best[i];int nf=3+rnd()%12;for(int j=0;j<nf;j++){int i=rnd()%(m+1);b[M+i]=-b[M+i];}mirror();}
    else {for(int i=0;i<=m;i++)b[M+i]=(rnd()&1)?1:-1;mirror();}
    long E=energy();long epBest=E;long since=0;long it=0;
    derived(dbest,dE);
    for(int i=0;i<=m;i++)tabu[i]=0;
    while(since<stall){
      if((steps&255)==0){if((double)(clock()-t0)/CLOCKS_PER_SEC>=secs){*steps_out=steps;return bestE;}}
      steps++;it++;
      long bE=1L<<60;int bi=-1;int nt=0;
      for(int i=0;i<=m;i++){
        int j=n-1-i;
        int ai=-2*b[M+i];int*p=b+M+i;int aj=(i==m)?0:-2*b[M+j];int*q=b+M+j;long e=0;
        for(int k=2;k<n;k+=2){int c=C[k]+ai*(p[k]+p[-k])+aj*(q[k]+q[-k]);e+=c*c;}
        if(i<m){int k=j-i;long cw=C[k]+ai*(p[k]+p[-k])+aj*(q[k]+q[-k]);long cr=cw+4*b[M+i]*b[M+j];e+=cr*cr-cw*cw;}
        if(tabu[i]>it && e>=bestE && e>=epBest)continue;
        if(e<bE){bE=e;bi=i;nt=1;}
        else if(e==bE){nt++;if(rnd()%nt==0)bi=i;}
      }
      if(bi<0){since++;continue;}
      {int i=bi;int j=n-1-i;int ai=-2*b[M+i];int*p=b+M+i;int aj=(i==m)?0:-2*b[M+j];int*q=b+M+j;
       for(int k=1;k<n;k++)C[k]+=ai*(p[k]+p[-k])+aj*(q[k]+q[-k]);
       if(i<m){C[j-i]+=4*b[M+i]*b[M+j];b[M+j]=-b[M+j];}
       b[M+i]=-b[M+i];}
      E=bE;tabu[bi]=it+tmin+rnd()%(tmax-tmin+1);
      if(E<epBest){epBest=E;since=0;}else since++;
      if(E<bestE){bestE=E;for(int i=0;i<n;i++)best[i]=b[M+i];}
      derived(dbest,dE);
    }
  }
}
'''
so = os.path.join(W, 'sk.so')
if not os.path.exists(so):
    open(os.path.join(W, 'sk.c'), 'w').write(SRC)
    env = dict(os.environ, TMPDIR=W)
    r = subprocess.run(['gcc', '-O3', '-march=native', '-shared', '-fPIC', '-o', so, os.path.join(W, 'sk.c')], env=env, capture_output=True, text=True)
    print('gcc', r.returncode, r.stderr[:800])
lib = ctypes.CDLL(so)
lib.run2.restype = ctypes.c_long
lib.run2.argtypes = [ctypes.c_char_p, ctypes.c_int, ctypes.c_char_p, ctypes.POINTER(ctypes.c_long), ctypes.c_double, ctypes.c_uint64, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.POINTER(ctypes.c_long)]
n = int(sys.argv[1]); secs = float(sys.argv[2]); seed = int(sys.argv[3]); stall = int(sys.argv[4]); tmin = int(sys.argv[5]); tmax = int(sys.argv[6]); pbest = int(sys.argv[7])
out = sys.argv[8]; chunk = float(sys.argv[9])
T = 178
def energy(a):
    L = len(a)
    return sum(sum(a[i]*a[i+k] for i in range(L-k))**2 for k in range(1, L))
def dec(raw):
    return [x if x < 128 else x - 256 for x in raw]
random.seed(seed)
m = (n - 1) // 2
a = [random.choice((1, -1)) for _ in range(n)]
for d in range(1, m + 1):
    a[m + d] = (-1 if d & 1 else 1) * a[m - d]
buf = ctypes.create_string_buffer(bytes([x & 255 for x in a]), n)
dbuf = ctypes.create_string_buffer(T)
dE = ctypes.c_long(1 << 60)
if os.path.exists(out):
    t = ''.join(open(out).read().split()); dE.value = energy([1 if c == '+' else -1 for c in t])
last = dE.value
done = 0.0; c = 0
while done < secs - 1e-9:
    d = min(chunk, secs - done)
    st = ctypes.c_long(0)
    E = lib.run2(buf, n, dbuf, ctypes.byref(dE), d, seed * 1000 + c, stall, tmin, tmax, pbest, ctypes.byref(st))
    done += d; c += 1
    if c == 1:
        assert energy(dec(buf.raw[:n])) == E, 'skew energy mismatch'
    if dE.value < last:
        a = dec(dbuf.raw[:T])
        assert energy(a) == dE.value, 'derived mismatch'
        last = dE.value
        tmp = out + '.tmp'
        open(tmp, 'w').write(''.join('+' if x == 1 else '-' for x in a) + '\n')
        os.replace(tmp, out)
    print('t=%.0f skewE=%d skewMF=%.4f derivedE=%d MF178=%.4f steps=%d' % (done, E, n*n/2/E, last, T*T/2/last, st.value), flush=True)
