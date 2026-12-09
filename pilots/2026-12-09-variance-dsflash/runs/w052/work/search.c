#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>

#define N 178
static int a[N];
static int c[N];
static long long E;
static int bestA[N]; static long long bestE = (1LL<<62);
static const char* outfile="best.txt";

static unsigned long long rngstate;
static inline unsigned long long xr(){ unsigned long long x=rngstate; x^=x<<13; x^=x>>7; x^=x<<17; rngstate=x; return x;}
static inline double urand(){ return (xr()>>11)*(1.0/9007199254740992.0);}
static inline int irand(int m){ return (int)(xr()%(unsigned)m); }

static void compute(){
  for(int k=1;k<N;k++){ int s=0; for(int i=0;i+k<N;i++) s+=a[i]*a[i+k]; c[k]=s;}
  long long e=0; for(int k=1;k<N;k++) e+=(long long)c[k]*c[k]; E=e;
}
static int delta_[N];
static inline long long deltaE(int j){
  long long d=0; int aj=a[j];
  for(int k=1;k<N;k++){
    int t=0;
    if(j+k<N) t+=a[j+k];
    if(j-k>=0) t+=a[j-k];
    int dk = -2*aj*t;
    delta_[k]=dk;
    d += 2LL*c[k]*dk + (long long)dk*dk;
  }
  return d;
}
static void applyFlip(int j){
  a[j]=-a[j];
  for(int k=1;k<N;k++) c[k]+=delta_[k];
}
static void saveBest(){
  FILE*f=fopen(outfile,"w");
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void checkBest(){
  if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(a)); saveBest(); }
}

static void randomInit(){ for(int i=0;i<N;i++) a[i]= (xr()&1)?1:-1; compute(); }

/* tabu search run for `iters` iterations */
static void tabu(long long iters, int tenureLo, int tenureHi){
  int *tabu_until = calloc(N,sizeof(int));
  long long iter=0;
  long long localBest=E;
  long long lastImp=0;
  while(iter<iters){
    long long bestd=1LL<<62; int bj=-1;
    for(int j=0;j<N;j++){
      long long d=deltaE(j);
      int isTabu = tabu_until[j]>iter;
      if(isTabu && !(E+d<localBest)) continue;
      if(d<bestd || (d==bestd && (xr()&1))){ bestd=d; bj=j; }
    }
    if(bj<0){ /* all tabu: pick random */
      bj=irand(N); bestd=deltaE(bj);
    } else { bestd=deltaE(bj); }
    applyFlip(bj);
    E+=bestd;
    tabu_until[bj]= (int)(iter + tenureLo + irand(tenureHi-tenureLo+1));
    iter++;
    if(E<localBest){ localBest=E; lastImp=iter; }
    checkBest();
    if(iter-lastImp > 20000){
      /* restart */
      randomInit(); localBest=E; lastImp=iter;
      memset(tabu_until,0,sizeof(int)*N);
    }
  }
  free(tabu_until);
}

/* simulated annealing */
static void sa(long long iters, double T0, double T1){
  double T=T0;
  double cool=pow(T1/T0, 1.0/(double)iters);
  for(long long it=0; it<iters; it++){
    int j=irand(N);
    long long d=deltaE(j);
    if(d<=0 || urand()< exp(-(double)d/T)){ applyFlip(j); E+=d; checkBest(); }
    T*=cool;
  }
}

int main(int argc,char**argv){
  long long seed = argc>1?atoll(argv[1]):12345;
  int mode = argc>2?atoi(argv[2]):0;
  long long iters = argc>3?atoll(argv[3]):1000000;
  rngstate = seed*2862933555777941757ULL + 3037000493ULL; if(!rngstate) rngstate=1;
  for(int i=0;i<50;i++) xr();
  if(argc>4) outfile=argv[4];
  randomInit();
  if(mode==0) tabu(iters, 3, 12);
  else if(mode==1) tabu(iters, 1, 6);
  else if(mode==2) sa(iters, 8.0, 0.02);
  else if(mode==3) sa(iters, 30.0, 0.05);
  fprintf(stderr,"bestE=%lld\n",bestE);
  printf("%lld\n",bestE);
  return 0;
}
