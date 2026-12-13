#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <limits.h>
#include <time.h>

#define MAXN 256
static int n = 178;
static signed char a[MAXN];
static int c[MAXN];
static long long E;
static signed char besta[MAXN];
static long long bestE = LLONG_MAX;
static const char *outpath = "/work/best.txt";

static unsigned long long rs;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int m){ return (int)(xr()%(unsigned long long)m); }
static inline double urand(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void full_eval(void){
  for(int k=1;k<n;k++){ int s=0; for(int i=0;i+k<n;i++) s+=a[i]*a[i+k]; c[k]=s; }
  long long e=0; for(int k=1;k<n;k++) e+=(long long)c[k]*c[k]; E=e;
}

static inline int calcDE(int i){
  int ai=a[i], d=0;
  for(int k=1;k<n;k++){
    int s=0, j;
    j=i+k; if(j<n) s+=a[j];
    j=i-k; if(j>=0) s+=a[j];
    int nc=c[k]-2*ai*s;
    d += nc*nc - c[k]*c[k];
  }
  return d;
}

static inline void applyFlip(int i,int dE){
  int ai=a[i];
  for(int k=1;k<n;k++){
    int s=0, j;
    j=i+k; if(j<n) s+=a[j];
    j=i-k; if(j>=0) s+=a[j];
    c[k]-=2*ai*s;
  }
  a[i]=-ai; E+=dE;
}

static void saveBest(void){
  FILE *f=fopen(outpath,"w");
  if(!f) return;
  for(int i=0;i<n;i++) fputc(besta[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static inline void offerBest(long long it){
  if(E<bestE){
    bestE=E; memcpy(besta,a,n); saveBest();
    fprintf(stderr,"BEST E=%lld  (%ld)\n",bestE,(long)it); fflush(stderr);
  }
}

/* ---------------- SA ---------------- */
static void sa_run(double T0,double T1,long iters,int reheat){
  for(int i=0;i<n;i++) a[i]=(xr()&1)?1:-1;
  full_eval();
  offerBest(0);
  double T=T0;
  long seg=iters/40; if(seg<1) seg=1;
  for(long it=0; it<iters; it++){
    if(it%seg==0){
      double f=(double)it/(double)iters;
      T=T0*pow(T1/T0,f);
    }
    int i=rndi(n);
    int d=calcDE(i);
    if(d<=0 || urand()<exp(-(double)d/T)){
      applyFlip(i,d);
      offerBest(it);
    }
  }
  (void)reheat;
}

/* ---------------- ILS: steepest descent + kicks ---------------- */
static int descent(void){
  for(;;){
    int bi=-1, bd=INT_MAX, ties=0;
    for(int i=0;i<n;i++){
      int d=calcDE(i);
      if(d<bd){ bd=d; bi=i; ties=1; }
      else if(d==bd){ ties++; if(rndi(ties)==0) bi=i; }
    }
    if(bd>=0 || bi<0) return 0;
    applyFlip(bi,bd);
  }
}

static void ils_run(double tlimit,int kickmax){
  for(int i=0;i<n;i++) a[i]=(xr()&1)?1:-1;
  full_eval();
  descent();
  offerBest(0);
  while(now()<tlimit){
    /* kick */
    int k=1+rndi(kickmax);
    for(int t=0;t<k;t++){
      int i=rndi(n);
      int d=calcDE(i);
      applyFlip(i,d);
    }
    descent();
    offerBest(0);
    if(E>bestE+ (long long)(0.6*n)){ /* restart if drifted far */
      for(int i=0;i<n;i++) a[i]=(xr()&1)?1:-1;
      full_eval();
      descent();
    }
  }
}

/* ---------------- Tabu ---------------- */
static void tabu_run(double tlimit,int tenureBase){
  static int tabuUntil[MAXN];
  for(int i=0;i<n;i++) a[i]=(xr()&1)?1:-1;
  full_eval();
  for(int i=0;i<n;i++) tabuUntil[i]=0;
  long it=0;
  while(now()<tlimit){
    it++;
    int bi=-1,bd=INT_MAX,ties=0;
    long long curE=E;
    for(int i=0;i<n;i++){
      int d=calcDE(i);
      int isTabu = tabuUntil[i]>it;
      if(isTabu && !(curE+d<bestE)) continue;
      if(d<bd){ bd=d; bi=i; ties=1; }
      else if(d==bd){ ties++; if(rndi(ties)==0) bi=i; }
    }
    if(bi<0){ for(int i=0;i<n;i++) tabuUntil[i]=0; continue; }
    applyFlip(bi,bd);
    tabuUntil[bi]=it+tenureBase/2+rndi(tenureBase+1);
    offerBest(it);
  }
}

int main(int argc,char**argv){
  double total = argc>1? atof(argv[1]) : 60.0;
  rs = argc>2? strtoull(argv[2],0,10) : 88172645463325252ULL;
  int mode = argc>3? atoi(argv[3]) : 0;
  if(rs==0) rs=1234567;
  double t0=now();
  if(mode==0){ /* mixed: SA restarts */
    double T0 = argc>4? atof(argv[4]) : 60.0;
    double T1 = argc>5? atof(argv[5]) : 0.5;
    while(now()-t0 < total){
      sa_run(T0,T1,2000000,0);
    }
  } else if(mode==1){
    ils_run(t0+total, argc>4?atoi(argv[4]):5);
  } else if(mode==2){
    tabu_run(t0+total, argc>4?atoi(argv[4]):40);
  }
  fprintf(stderr,"FINAL best E=%lld\n",bestE);
  printf("%lld\n",bestE);
  return 0;
}
