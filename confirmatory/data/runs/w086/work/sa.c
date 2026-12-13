#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include <limits.h>

#define MAXN 200
#define SZ (3*MAXN+8)

static int N=178;
static int A[SZ];
static int C[MAXN];
static long long E;
static int curSeq[MAXN];
static long long bestE;
static double TL;
static struct timespec ts0;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd()%(unsigned)n); }
static inline double rnd01(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }
#define GB(i) (A[N+(i)])

static double now(void){
  struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
  return (t.tv_sec-ts0.tv_sec)+(t.tv_nsec-ts0.tv_nsec)*1e-9;
}
static void recompute(void){
  int k,i;
  for(k=1;k<N;k++){ int c=0; for(i=1;i+k<=N;i++) c+=GB(i)*GB(i+k); C[k]=c; }
  E=0; for(k=1;k<N;k++) E+=(long long)C[k]*C[k];
}
static inline long long delta1(int i){
  int ai=GB(i); int k; long long s=0; long long cnt=0;
  const int* p=A+N+i;
  for(k=1;k<N;k++){ int x=p[k]+p[-k]; s+=(long long)C[k]*x; cnt+=(x!=0); }
  return -4LL*ai*s + 16LL*cnt;
}
static inline void flip(int i){
  int ai=GB(i); int k; long long dE=0;
  const int* p=A+N+i;
  for(k=1;k<N;k++){ int d=-2*ai*(p[k]+p[-k]); dE+=2LL*C[k]*d+(long long)d*d; C[k]+=d; }
  A[N+i]=-ai; E+=dE;
}
static void saveBest(const char*path){
  FILE*f=fopen(path,"w"); int i;
  for(i=1;i<=N;i++) fputc(curSeq[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
int main(int argc,char**argv){
  unsigned long long seed = argc>1? strtoull(argv[1],0,10):1;
  TL = argc>2? atof(argv[2]) : 10.0;
  const char*out = argc>3? argv[3] : "/tmp/sa.txt";
  double T0 = argc>4? atof(argv[4]) : 8.0;
  double T1 = argc>5? atof(argv[5]) : 1.0;
  if(argc>6) N=atoi(argv[6]);
  clock_gettime(CLOCK_MONOTONIC,&ts0);
  rs = seed*2862933555777941757ULL + 3037000493ULL; if(!rs) rs=1;
  bestE=LLONG_MAX;
  long long totmv=0;
  /* precompute exp table for -dE/T with dE/T in [0,64) */
  while(now()<TL){
    for(int i=1;i<=N;i++) A[N+i]=(rnd()&1)?1:-1;
    recompute();
    if(E<bestE){ bestE=E; for(int i=1;i<=N;i++) curSeq[i]=GB(i); saveBest(out); }
    double tstart=now();
    double T=T0;
    long long mv=0;
    while(now()<TL){
      mv++;
      if((mv&65535)==0){
        double frac=(now()-tstart)/(TL-tstart);
        if(frac>=1.0) break;
        T = T0*pow(T1/T0,frac);
      }
      int i=1+rndn(N);
      long long d=delta1(i);
      if(d<=0 || rnd01()<exp(-(double)d/T)){
        flip(i);
        if(E<bestE){ bestE=E; for(int i2=1;i2<=N;i2++) curSeq[i2]=GB(i2); saveBest(out); }
      }
    }
    totmv+=mv;
  }
  fprintf(stderr,"N=%d best=%lld mv=%lld t=%.1f\n",N,bestE,totmv,now());
  return 0;
}
