import sys, os, ctypes, subprocess, time, random
D = os.path.dirname(os.path.abspath(__file__))
SRC = r'''
#include <stdint.h>
#include <math.h>
#include <string.h>
#define R 31
#define K 16
static int tri[K][K][K];
static int PT[K][105], PJ[K][105], PL[K][105], PMC[K][105], PMJ[K][105], PML[K][105];
static int cnt[560*27];
static int8_t *M;
static uint64_t s[2];
static inline uint64_t rnd(void){uint64_t s1=s[0],s0=s[1];s[0]=s0;s1^=s1<<23;s[1]=s1^s0^(s1>>17)^(s0>>26);return s[1]+s0;}
static inline double urnd(void){return (double)(rnd()>>11)*(1.0/9007199254740992.0);}
static void init(void){
  int t=0;for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++)tri[i][j][l]=t++;
  for(int c=0;c<K;c++){int p=0;
    for(int j=0;j<K;j++)for(int l=j+1;l<K;l++){ if(j==c||l==c)continue;
      int a[3]={c,j,l};int m[3]={0,0,0};
      int x[3]={c,j,l};
      for(int u=0;u<3;u++)for(int v=u+1;v<3;v++)if(x[v]<x[u]){int tt=x[u];x[u]=x[v];x[v]=tt;}
      int mult[3]={9,3,1};
      for(int u=0;u<3;u++)for(int v=0;v<3;v++)if(a[u]==x[v])m[u]=mult[v];
      PT[c][p]=tri[x[0]][x[1]][x[2]]*27;PJ[c][p]=j;PL[c][p]=l;PMC[c][p]=m[0];PMJ[c][p]=m[1];PML[c][p]=m[2];p++;}
  }
}
static inline int flip(int r,int c,int b){
  int8_t *row=M+r*K;int a=row[c];int delta=0;
  for(int p=0;p<105;p++){int base=PT[c][p]+row[PJ[c][p]]*PMJ[c][p]+row[PL[c][p]]*PML[c][p];
    int *q=&cnt[base+b*PMC[c][p]];int *o=&cnt[base+a*PMC[c][p]];
    delta+=((*q)++==0);delta-=(--(*o)==0);}
  row[c]=b;return delta;
}
int sa2(int8_t *M_, uint64_t seed, long long iters, double T0, double T1, int8_t *best, int maxdeg, int pcell){
  M=M_;init();
  s[0]=seed*0x9E3779B97F4A7C15ULL+1;s[1]=seed^0xDEADBEEFCAFEBABEULL;for(int i=0;i<20;i++)rnd();
  int8_t mono[27][27];int nm=0;
  for(int e=1;e<27;e++){int ex=e/9,ey=(e/3)%3,ez=e%3; if(ex+ey+ez>maxdeg)continue;
    for(int r=0;r<27;r++){int x=r/9,y=(r/3)%3,z=r%3;int v=1;
      for(int i=0;i<ex;i++)v*=x;for(int i=0;i<ey;i++)v*=y;for(int i=0;i<ez;i++)v*=z;mono[nm][r]=v%3;}
    nm++;}
  memset(cnt,0,sizeof(cnt));
  int score=0;
  for(int r=0;r<R;r++)for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){
    int *p=&cnt[tri[i][j][l]*27+9*M[r*K+i]+3*M[r*K+j]+M[r*K+l]]; if((*p)++==0)score++;}
  int bs=score;memcpy(best,M,R*K);
  double T=T0;double f=pow(T1/T0,1.0/(double)(iters/64+1));
  for(long long it=0;it<iters;it++){
    if((it&63)==0)T*=f;
    uint64_t x=rnd();
    int c=(x>>20)%K;
    if((int)((x>>30)%100)<pcell){
      int r=27+((x>>8)&3);int a=M[r*K+c];int b=(a+1+((x>>40)&1))%3;
      int d=flip(r,c,b);
      if(d<0 && urnd()>=exp(d/T)){flip(r,c,a);} else score+=d;
    } else {
      int m=(x>>44)%nm;int k=1+((x>>40)&1);int8_t old[27];int d=0;
      for(int r=0;r<27;r++){old[r]=M[r*K+c];int v=mono[m][r];if(v){d+=flip(r,c,(old[r]+k*v)%3);}}
      if(d<0 && urnd()>=exp(d/T)){for(int r=0;r<27;r++)if(M[r*K+c]!=old[r])flip(r,c,old[r]);} else score+=d;
    }
    if(score>bs){bs=score;memcpy(best,M,R*K);}
  }
  return bs;
}
'''
so = os.path.join(D, 'sb.so')
if not os.path.exists(so):
    open(os.path.join(D, 'sb.c'), 'w').write(SRC)
    subprocess.check_call(['gcc', '-O2', '-shared', '-fPIC', '-o', so, os.path.join(D, 'sb.c'), '-lm'])
lib = ctypes.CDLL(so)
lib.sa2.argtypes = [ctypes.c_char_p, ctypes.c_uint64, ctypes.c_longlong, ctypes.c_double, ctypes.c_double, ctypes.c_char_p, ctypes.c_int, ctypes.c_int]
lib.sa2.restype = ctypes.c_int
seed = int(sys.argv[1]); iters = int(float(sys.argv[2])); T0 = float(sys.argv[3]); T1 = float(sys.argv[4])
maxdeg = int(sys.argv[5]); pcell = int(sys.argv[6]); nrest = int(sys.argv[7])
for k in range(nrest):
    rng = random.Random(seed + k)
    M = bytearray(31 * 16)
    for c in range(16):
        a = [rng.randrange(3) for _ in range(3)]
        for r in range(27):
            M[r * 16 + c] = (a[0] * (r // 9) + a[1] * ((r // 3) % 3) + a[2] * (r % 3)) % 3
        for r in range(27, 31):
            M[r * 16 + c] = rng.randrange(3)
    buf = ctypes.create_string_buffer(bytes(M), 31 * 16)
    best = ctypes.create_string_buffer(31 * 16)
    t = time.process_time()
    sc = lib.sa2(buf, seed + k, iters, T0, T1, best, maxdeg, pcell)
    Mb = list(best.raw)
    print('seed', seed + k, 'score', sc, 'time', round(time.process_time() - t, 2), flush=True)
    open(os.path.join(D, 'm_%d.txt' % (seed + k)), 'w').write(
        '\n'.join(' '.join(str(Mb[r * 16 + c]) for c in range(16)) for r in range(31)) + '\n')
