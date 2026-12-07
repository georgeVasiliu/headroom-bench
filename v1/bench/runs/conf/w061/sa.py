import sys, os, ctypes, subprocess, time
D = os.path.dirname(os.path.abspath(__file__))
SRC = r'''
#include <stdint.h>
#include <math.h>
#include <string.h>
#define R 31
#define K 16
static int tri[K][K][K];
static int PT[K][105], PJ[K][105], PL[K][105], PMC[K][105], PMJ[K][105], PML[K][105];
static int inited=0;
static uint64_t s[2];
static inline uint64_t rnd(void){uint64_t s1=s[0],s0=s[1];s[0]=s0;s1^=s1<<23;s[1]=s1^s0^(s1>>17)^(s0>>26);return s[1]+s0;}
static void init(void){
  int t=0;for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++)tri[i][j][l]=t++;
  for(int c=0;c<K;c++){int p=0;
    for(int j=0;j<K;j++)for(int l=j+1;l<K;l++){ if(j==c||l==c)continue;
      int a[3]={c,j,l};int m[3]={0,0,0};
      /* sort */
      int x[3]={c,j,l};
      for(int u=0;u<3;u++)for(int v=u+1;v<3;v++)if(x[v]<x[u]){int tt=x[u];x[u]=x[v];x[v]=tt;}
      int mult[3]={9,3,1};
      for(int u=0;u<3;u++)for(int v=0;v<3;v++)if(a[u]==x[v])m[u]=mult[v];
      PT[c][p]=tri[x[0]][x[1]][x[2]]*27;PJ[c][p]=j;PL[c][p]=l;PMC[c][p]=m[0];PMJ[c][p]=m[1];PML[c][p]=m[2];p++;}
  }
  inited=1;
}
int sa(int8_t *M, uint64_t seed, long long iters, double T0, double T1, int8_t *best){
  static int cnt[560*27];
  if(!inited)init();
  s[0]=seed*0x9E3779B97F4A7C15ULL+1;s[1]=seed^0xDEADBEEFCAFEBABEULL;for(int i=0;i<20;i++)rnd();
  memset(cnt,0,sizeof(cnt));
  int score=0;
  for(int r=0;r<R;r++)for(int i=0;i<K;i++)for(int j=i+1;j<K;j++)for(int l=j+1;l<K;l++){
    int *p=&cnt[tri[i][j][l]*27+9*M[r*K+i]+3*M[r*K+j]+M[r*K+l]]; if((*p)++==0)score++;}
  int bs=score;memcpy(best,M,R*K);
  double T=T0;double f=pow(T1/T0,1.0/(double)(iters/1024+1));
  double thr[64];for(int d=0;d<64;d++)thr[d]=exp(-d/T);
  for(long long it=0;it<iters;it++){
    if((it&1023)==0){T*=f;for(int d=0;d<64;d++)thr[d]=exp(-d/T);}
    uint64_t x=rnd();
    int r=(x>>8)%R,c=(x>>20)%K;int8_t *row=M+r*K;int a=row[c];int b=(a+1+((x>>40)&1))%3;
    int delta=0;int idx[105];
    for(int p=0;p<105;p++){int base=PT[c][p]+row[PJ[c][p]]*PMJ[c][p]+row[PL[c][p]]*PML[c][p];idx[p]=base;
      delta+=(cnt[base+b*PMC[c][p]]==0)-(cnt[base+a*PMC[c][p]]==1);}
    if(delta<0){ int d=-delta; if(d>=64) continue; if((double)(rnd()>>11)*(1.0/9007199254740992.0)>=thr[d])continue;}
    for(int p=0;p<105;p++){cnt[idx[p]+a*PMC[c][p]]--;cnt[idx[p]+b*PMC[c][p]]++;}
    row[c]=b;score+=delta;
    if(score>bs){bs=score;memcpy(best,M,R*K);}
  }
  return bs;
}
'''
so = os.path.join(D, 'sa.so')
if not os.path.exists(so):
    open(os.path.join(D, 'sa.c'), 'w').write(SRC)
    subprocess.check_call(['gcc', '-O2', '-shared', '-fPIC', '-o', so, os.path.join(D, 'sa.c'), '-lm'])
lib = ctypes.CDLL(so)
lib.sa.argtypes = [ctypes.c_char_p, ctypes.c_uint64, ctypes.c_longlong, ctypes.c_double, ctypes.c_double, ctypes.c_char_p]
lib.sa.restype = ctypes.c_int

def score(M):
    cols = [[M[r * 16 + c] for r in range(31)] for c in range(16)]
    t = 0
    for i in range(16):
        for j in range(i + 1, 16):
            pr = [9 * cols[i][r] + 3 * cols[j][r] for r in range(31)]
            for l in range(j + 1, 16):
                t += len(set(pr[r] + cols[l][r] for r in range(31)))
    return t

def save(M, sc):
    bf = os.path.join(D, 'best_score.txt')
    cur = int(open(bf).read()) if os.path.exists(bf) else 0
    if sc > cur and score(M) == sc:
        txt = '\n'.join(' '.join(str(M[r * 16 + c]) for c in range(16)) for r in range(31)) + '\n'
        open(os.path.join(D, 'solution.txt'), 'w').write(txt)
        open(bf, 'w').write(str(sc))

import random
seed = int(sys.argv[1]); iters = int(float(sys.argv[2])); T0 = float(sys.argv[3]); T1 = float(sys.argv[4])
nrest = int(sys.argv[5]) if len(sys.argv) > 5 else 1
start = sys.argv[6] if len(sys.argv) > 6 else None
for k in range(nrest):
    rng = random.Random(seed + k)
    if start:
        M = bytearray(int(x) for x in open(os.path.join(D, start)).read().split())
    else:
        M = bytearray(rng.randrange(3) for _ in range(31 * 16))
    buf = ctypes.create_string_buffer(bytes(M), 31 * 16)
    best = ctypes.create_string_buffer(31 * 16)
    t = time.process_time()
    sc = lib.sa(buf, seed + k, iters, T0, T1, best)
    Mb = list(best.raw)
    print('seed', seed + k, 'score', sc, 'time', round(time.process_time() - t, 2), flush=True)
    save(Mb, sc)
