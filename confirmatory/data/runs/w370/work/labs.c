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
  for(; k<=m; k++){
    int dc = -2*ai*(a[i-k]+a[i+k]);
    dE += (long long)dc*(2*C[k]+dc);
  }
  if(i < n-1-i){
    for(; k<=kmax; k++){ int dc=-2*ai*a[i+k]; dE += (long long)dc*(2*C[k]+dc); }
  } else {
    for(; k<=kmax; k++){ int dc=-2*ai*a[i-k]; dE += (long long)dc*(2*C[k]+dc); }
  }
  return dE;
}

static inline void apply_flip(int i){
  const int ai=a[i];
  long long dE=0;
  int m = (i < n-1-i) ? i : (n-1-i);
  int kmax = (i > n-1-i) ? i : (n-1-i);
  int k=1;
  for(; k<=m; k++){
    int dc = -2*ai*(a[i-k]+a[i+k]);
    dE += (long long)dc*(2*C[k]+dc); C[k]+=dc;
  }
  if(i < n-1-i){
    for(; k<=kmax; k++){ int dc=-2*ai*a[i+k]; dE += (long long)dc*(2*C[k]+dc); C[k]+=dc; }
  } else {
    for(; k<=kmax; k++){ int dc=-2*ai*a[i-k]; dE += (long long)dc*(2*C[k]+dc); C[k]+=dc; }
  }
  a[i]=-ai; E+=dE;
}

static void save_best(void){
  FILE*f=fopen(outpath,"w");
  for(int i=0;i<n;i++) fputc(best_a[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

#define DMAXX 80000
static double acc[DMAXX];
static double tbl_T = -1.0;

static void build_tbl(double T){
  for(int d=0; d<DMAXX; d++) acc[d]=exp(-(double)d/T);
  tbl_T=T;
}

static void run_sa(double tlimit, double T0, double T1, int chunk){
  for(int i=0;i<n;i++) a[i]=(rnd()&1)?1:-1;
  init_C();
  if(E<best_E){ best_E=E; memcpy(best_a,a,sizeof(int)*n); save_best(); }
  double t0=now_s();
  double T=T0; build_tbl(T);
  long long steps=0;
  while(1){
    if((steps & 511)==0){
      double el=now_s()-t0;
      if(el>tlimit) break;
      double frac=el/tlimit;
      T = T0*pow(T1/T0,frac);
      if(T < tbl_T*0.93) build_tbl(T);
    }
    int i=(int)(rnd()%(unsigned)n);
    long long dE=delta_flip(i);
    if(dE<=0 || (dE<DMAXX && urand()<acc[dE])){
      apply_flip(i);
      if(E<best_E){ best_E=E; memcpy(best_a,a,sizeof(int)*n); save_best(); }
    }
    steps++;
  }
  fprintf(stderr,"  SA steps=%lld E_end=%lld best=%lld\n",steps,E,best_E);
}

/* multi-restart SA */
static void run_sa_multi(double tlimit, double T0, double T1, int nchunk){
  double t0=now_s();
  for(int c=0;c<nchunk;c++){
    double el=now_s()-t0;
    double left=tlimit-el;
    if(left<=0.01) break;
    double use=left/(double)(nchunk-c);
    run_sa(use,T0,T1,c);
  }
}

static int tabu_until[MAXN];
static void run_tabu(double tlimit, int tmin, int tmax){
  for(int i=0;i<n;i++) a[i]=(rnd()&1)?1:-1;
  init_C();
  if(E<best_E){ best_E=E; memcpy(best_a,a,sizeof(int)*n); save_best(); }
  double t0=now_s();
  long long iter=0;
  memset(tabu_until,0,sizeof(tabu_until));
  while(1){
    if((iter&31)==0){ if(now_s()-t0>tlimit) break; }
    long long bestd=0; int besti=-1;
    for(int i=0;i<n;i++){
      long long d=delta_flip(i);
      if(tabu_until[i]>(int)iter && E+d>=best_E) continue;
      if(besti<0 || d<bestd){ bestd=d; besti=i; }
    }
    if(besti<0) besti=(int)(rnd()%(unsigned)n);
    apply_flip(besti);
    tabu_until[besti]=(int)(iter+tmin+(int)(rnd()%(unsigned)(tmax-tmin+1)));
    if(E<best_E){ best_E=E; memcpy(best_a,a,sizeof(int)*n); save_best(); }
    iter++;
  }
  fprintf(stderr,"  tabu iters=%lld E_end=%lld best=%lld\n",iter,E,best_E);
}

/* steepest descent to local optimum */
static void descent(void){
  while(1){
    long long bd=0; int bi=-1;
    for(int i=0;i<n;i++){ long long d=delta_flip(i); if(d<bd){ bd=d; bi=i; } }
    if(bi<0) break;
    apply_flip(bi);
  }
}

/* ILS: descent + perturbation */
static void run_ils(double tlimit, int kick){
  for(int i=0;i<n;i++) a[i]=(rnd()&1)?1:-1;
  init_C(); descent();
  if(E<best_E){ best_E=E; memcpy(best_a,a,sizeof(int)*n); save_best(); }
  double t0=now_s();
  long long it=0;
  while(1){
    if((it&15)==0){ if(now_s()-t0>tlimit) break; }
    int saved[MAXN]; memcpy(saved,a,sizeof(int)*n);
    int sc[MAXN]; memcpy(sc,C,sizeof(int)*n); long long sE=E;
    int k=1+(int)(rnd()%(unsigned)kick);
    for(int t=0;t<k;t++){ int i=(int)(rnd()%(unsigned)n); apply_flip(i); }
    descent();
    if(E<best_E){ best_E=E; memcpy(best_a,a,sizeof(int)*n); save_best(); }
    else if(E>sE){ memcpy(a,saved,sizeof(int)*n); memcpy(C,sc,sizeof(int)*n); E=sE; }
    it++;
  }
  fprintf(stderr,"  ils iters=%lld best=%lld\n",it,best_E);
}

int main(int argc,char**argv){
  int mode = argc>1?atoi(argv[1]):0;
  double tlimit = argc>2?atof(argv[2]):5.0;
  rs = argc>3?strtoull(argv[3],0,10):88172645463325252ULL;
  if(argc>4) n=atoi(argv[4]);
  if(rs==0) rs=1;
  best_E=1LL<<60;
  outpath=getenv("OUT"); if(!outpath) outpath="best.txt";
  double T0 = argc>5?atof(argv[5]):30.0;
  double T1 = argc>6?atof(argv[6]):0.3;
  int tmin = argc>7?atoi(argv[7]):5;
  int tmax = argc>8?atoi(argv[8]):15;
  int nchunk = argc>9?atoi(argv[9]):4;
  if(mode==0) run_sa(tlimit,T0,T1,0);
  else if(mode==1) run_tabu(tlimit,tmin,tmax);
  else if(mode==2) run_sa_multi(tlimit,T0,T1,nchunk);
  else if(mode==3) run_ils(tlimit,tmin);
  save_best();
  fprintf(stderr,"BEST E=%lld score=%lld\n",best_E,15842000000LL/best_E);
  return 0;
}
