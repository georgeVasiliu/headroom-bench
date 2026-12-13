#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define N 178
#define PAD 8
static int pbuf[3*N + 2*PAD];
static int *p = pbuf + N + PAD;   /* p[-N-PAD..-1] and p[N..] are 0 */
static int C[N];
static int bestseq[N];
static long long Ebest = (1LL<<60);
static uint64_t rs;
static const char *outfile;

static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static double now(void){
  struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
  return t.tv_sec + 1e-9*t.tv_nsec;
}

static inline int deltaE(int j){
  int aj = p[j];
  int d = 0;
  for(int k=1;k<N;k++){
    int v = aj*(p[j+k]+p[j-k]);
    d += 4*v*v - 4*C[k]*v;
  }
  return d;
}

static inline void applyFlip(int j){
  int aj = p[j];
  for(int k=1;k<N;k++){
    int v = aj*(p[j+k]+p[j-k]);
    C[k] -= 2*v;
  }
  p[j] = -aj;
}

static long long computeE(void){
  long long e=0;
  for(int k=1;k<N;k++){
    int c=0;
    for(int i=0;i+k<N;i++) c += p[i]*p[i+k];
    C[k]=c; e += (long long)c*c;
  }
  return e;
}

static void saveBest(void){
  FILE *f=fopen(outfile,"w");
  if(!f) return;
  for(int i=0;i<N;i++) fputc(bestseq[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
}

static void recordBest(long long e){
  if(e < Ebest){
    Ebest = e;
    for(int i=0;i<N;i++) bestseq[i]=p[i];
    saveBest();
    fprintf(stderr,"E=%lld score=%lld\n", e, 15842000000LL/e);
  }
}

/* full neighbourhood steepest descent polish */
static long long polish(long long cur){
  for(;;){
    int bj=-1; int bd=0;
    for(int j=0;j<N;j++){
      int d=deltaE(j);
      if(d<bd){ bd=d; bj=j; }
    }
    if(bj<0) return cur;
    applyFlip(bj); cur += bd;
  }
}

static void randomInit(void){
  memset(pbuf,0,sizeof(pbuf));
  for(int i=0;i<N;i++) p[i] = (xr()&1)?1:-1;
}

int main(int argc,char**argv){
  rs = argc>1? strtoull(argv[1],0,10) : 88172645463325252ULL;
  if(!rs) rs=12345;
  double T = argc>2? atof(argv[2]) : 10.0;
  outfile = argc>3? argv[3] : "best.txt";
  double t0 = now(), tstop = t0 + T;

  randomInit();
  long long cur = computeE();
  recordBest(cur);

  int Ls[8] = {50, 200, 800, 2500, 6000, 15000, 40000, 120000};
  int nl = 8;
  int *hist = malloc(sizeof(int)*200000);
  long long iters=0;

  while(now() < tstop){
    /* restart: random init (occasionally perturb the best) */
    if((xr()%4)==0 && Ebest < (1LL<<50)){
      memset(pbuf,0,sizeof(pbuf));
      for(int i=0;i<N;i++) p[i]=bestseq[i];
      int flips = 5 + (int)(xr()% (N/3));
      for(int t=0;t<flips;t++){ int j=xr()%N; p[j]=-p[j]; }
      cur = computeE();
    } else {
      randomInit();
      cur = computeE();
    }
    int L = Ls[xr()%nl];
    for(int i=0;i<L;i++) hist[i]=(int)cur;
    int idx=0;
    long long limit = iters + (long long)(2000000 + (xr()%2000000));
    while(iters < limit){
      for(int rep=0; rep<2048; rep++, iters++){
        int j = (int)(xr()%N);
        int d = deltaE(j);
        long long ne = cur + d;
        if(ne <= hist[idx] || ne <= cur){
          applyFlip(j); cur = ne;
          if(cur < Ebest) recordBest(cur);
        }
        if(cur < hist[idx]) hist[idx]=(int)cur;
        if(++idx==L) idx=0;
      }
      if(now() >= tstop){ iters = limit; break; }
    }
    long long e2 = polish(cur);
    if(e2 < Ebest){ recordBest(e2); }
    cur = e2;
  }
  fprintf(stderr,"final best E=%lld iters=%lld\n", Ebest, iters);
  return 0;
}
