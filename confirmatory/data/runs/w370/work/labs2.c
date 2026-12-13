#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define MAXN 256
static int n = 178;
static int a[MAXN];
static int C[MAXN];
static long long E;
static unsigned long long rs;
static int best_a[MAXN];
static long long best_E;
static const char *outpath;

static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }
static double now_s(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void init_C(void){
  for(int k=1;k<n;k++){ int c=0; for(int i=0;i+k<n;i++) c+=a[i]*a[i+k]; C[k]=c; }
  E=0; for(int k=1;k<n;k++) E+=(long long)C[k]*C[k];
}

static inline long long delta_flip(int i){
  const int ai=a[i];
  long long dE=0;
  int m = (i < n-1-i) ? i : (n-1-i);
  int kmax = (i > n-1-i) ? i : (n-1-i);
  int k=1;
  for(; k<=m; k++){ int dc = -2*ai*(a[i-k]+a[i+k]); dE += (long long)dc*(2*C[k]+dc); }
  if(i < n-1-i){ for(; k<=kmax; k++){ int dc=-2*ai*a[i+k]; dE += (long long)dc*(2*C[k]+dc); } }
  else { for(; k<=kmax; k++){ int dc=-2*ai*a[i-k]; dE += (long long)dc*(2*C[k]+dc); } }
  return dE;
}

static inline void apply_flip(int i){
  const int ai=a[i];
  long long dE=0;
  int m = (i < n-1-i) ? i : (n-1-i);
  int kmax = (i > n-1-i) ? i : (n-1-i);
  int k=1;
  for(; k<=m; k++){ int dc = -2*ai*(a[i-k]+a[i+k]); dE += (long long)dc*(2*C[k]+dc); C[k]+=dc; }
  if(i < n-1-i){ for(; k<=kmax; k++){ int dc=-2*ai*a[i+k]; dE += (long long)dc*(2*C[k]+dc); C[k]+=dc; } }
  else { for(; k<=kmax; k++){ int dc=-2*ai*a[i-k]; dE += (long long)dc*(2*C[k]+dc); C[k]+=dc; } }
  a[i]=-ai; E+=dE;
}

static void save_best(void){
  FILE*f=fopen(outpath,"w");
  for(int i=0;i<n;i++) fputc(best_a[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static inline void note_best(void){
  if(E<best_E){ best_E=E; memcpy(best_a,a,sizeof(int)*n); save_best();
    fprintf(stderr,"  new best E=%lld (F=%.3f score=%lld)\n",E,(double)n*n/(2.0*E),15842000000LL/E); }
}

static int tabu_until[MAXN];
static int scratch[MAXN];

/* one tabu round; returns after `maxiter` iters or stagnation */
static void tabu_round(long long maxiter,int tmin,int tmax,int stag){
  memset(tabu_until,0,sizeof(tabu_until));
  long long since=0;
  for(long long iter=1; iter<=maxiter; iter++){
    long long bd=0; int bi=-1;
    for(int i=0;i<n;i++){
      long long d=delta_flip(i);
      if(tabu_until[i]>(int)iter && E+d>=best_E) continue;
      if(bi<0 || d<bd){ bd=d; bi=i; }
    }
    if(bi<0) bi=(int)(rnd()%(unsigned)n);
    apply_flip(bi);
    tabu_until[bi]=(int)(iter+tmin+(int)(rnd()%(unsigned)(tmax-tmin+1)));
    if(E<best_E){ best_E=E; memcpy(best_a,a,sizeof(int)*n); save_best(); since=0;
      fprintf(stderr,"  new best E=%lld (F=%.3f score=%lld)\n",E,(double)n*n/(2.0*E),15842000000LL/E); }
    else if(++since>stag) return;
  }
}

static void kick_from_best(int k){
  memcpy(a,best_a,sizeof(int)*n);
  for(int t=0;t<k;t++){ int i=(int)(rnd()%(unsigned)n); a[i]=-a[i]; }
  init_C();
}

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):5.0;
  rs = argc>2?strtoull(argv[2],0,10):88172645463325252ULL;
  if(argc>3) n=atoi(argv[3]);
  if(rs==0) rs=1;
  best_E=1LL<<60;
  outpath=getenv("OUT"); if(!outpath) outpath="best.txt";
  int tmin = argc>4?atoi(argv[4]):5;
  int tmax = argc>5?atoi(argv[5]):15;
  int stag = argc>6?atoi(argv[6]):2000;
  long long maxiter = argc>7?atoll(argv[7]):20000;
  int seedmode = argc>8?atoi(argv[8]):0;
  double t0=now_s();
  long long rounds=0, totit=0;
  while(1){
    if(now_s()-t0>tlimit) break;
    if(rounds==0 || urand()<0.25){
      for(int i=0;i<n;i++) a[i]=(rnd()&1)?1:-1;
      init_C();
    } else {
      int k=2+(int)(rnd()%8u);
      kick_from_best(k);
    }
    if(E<best_E){ best_E=E; memcpy(best_a,a,sizeof(int)*n); save_best();
      fprintf(stderr,"  new best E=%lld (F=%.3f score=%lld)\n",E,(double)n*n/(2.0*E),15842000000LL/E); }
    tabu_round(maxiter,tmin,tmax,stag);
    rounds++;
    if(now_s()-t0>tlimit) break;
  }
  save_best();
  fprintf(stderr,"rounds=%lld BEST E=%lld F=%.3f score=%lld\n",rounds,best_E,(double)n*n/(2.0*best_E),15842000000LL/best_E);
  return 0;
}
