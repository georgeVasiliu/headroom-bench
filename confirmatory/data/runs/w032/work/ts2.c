#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <limits.h>

#define N 178
static int a[N+2];
static int C[N];
static long long E;
static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline unsigned int rndn(int n){ return (unsigned int)(rnd64()%(unsigned long long)n); }
static inline double urand(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0); }

static int best[N+2];
static long long bestE=(long long)1<<60;
static const char*outfile;
static double tstart;
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void initC(void){
  for(int k=1;k<N;k++){ int s=0; for(int i=1;i+k<=N;i++) s+=a[i]*a[i+k]; C[k]=s; }
  E=0; for(int k=1;k<N;k++) E+=(long long)C[k]*C[k];
}
static void saveBest(void){
  if(E<bestE){
    bestE=E; memcpy(best,a,sizeof(a));
    FILE*f=fopen(outfile,"w");
    for(int i=1;i<=N;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
    fprintf(stderr,"[%.1fs] E=%lld score=%lld\n",now()-tstart,bestE,(long long)(15842000000LL/bestE));
    fflush(stderr);
  }
}

static inline int deltaE(int i){
  int x=a[i]; int m1=i-1,m2=N-i;
  int K1=m1<m2?m1:m2; int d=0;
  for(int k=1;k<=K1;k++){ int t=a[i-k]+a[i+k]; int c=C[k]; int nc=c-2*x*t; d+=(nc-c)*(nc+c); }
  if(m1>m2){ for(int k=K1+1;k<=m1;k++){ int t=a[i-k]; int c=C[k]; int nc=c-2*x*t; d+=(nc-c)*(nc+c);} }
  else { for(int k=K1+1;k<=m2;k++){ int t=a[i+k]; int c=C[k]; int nc=c-2*x*t; d+=(nc-c)*(nc+c);} }
  return d;
}
static inline void doFlip(int i){
  int x=a[i]; int m1=i-1,m2=N-i;
  int K1=m1<m2?m1:m2;
  for(int k=1;k<=K1;k++){ int t=a[i-k]+a[i+k]; int nc=C[k]-2*x*t; E+=(long long)(nc-C[k])*(nc+C[k]); C[k]=nc; }
  if(m1>m2){ for(int k=K1+1;k<=m1;k++){ int t=a[i-k]; int nc=C[k]-2*x*t; E+=(long long)(nc-C[k])*(nc+C[k]); C[k]=nc;} }
  else { for(int k=K1+1;k<=m2;k++){ int t=a[i+k]; int nc=C[k]-2*x*t; E+=(long long)(nc-C[k])*(nc+C[k]); C[k]=nc;} }
  a[i]=-x;
}

static inline int pairDelta(int i,int apply){
  int m=N+1-i; int ai=a[i], am=a[m];
  int m1=i-1,m2=N-i;
  int K1=m1<m2?m1:m2; int K2=m1>m2?m1:m2;
  int k0=m-i; int corr=4*ai*am;
  int d=0;
  for(int k=1;k<=K1;k++){
    int t1=a[i-k]+a[i+k], t2=a[m-k]+a[m+k];
    int c=C[k];
    int nc=c-2*ai*t1-2*am*t2+((k==k0)?corr:0);
    d+=(nc-c)*(nc+c);
    if(apply){ E+=(long long)(nc-c)*(nc+c); C[k]=nc; }
  }
  if(m1>m2){
    for(int k=K1+1;k<=K2;k++){ int t1=a[i-k]; int c=C[k]; int nc=c-2*ai*t1+((k==k0)?corr:0); d+=(nc-c)*(nc+c); if(apply){E+=(long long)(nc-c)*(nc+c); C[k]=nc;} }
  } else {
    for(int k=K1+1;k<=K2;k++){ int t1=a[i+k]; int c=C[k]; int nc=c-2*ai*t1+((k==k0)?corr:0); d+=(nc-c)*(nc+c); if(apply){E+=(long long)(nc-c)*(nc+c); C[k]=nc;} }
  }
  if(apply){ a[i]=-ai; a[m]=-am; }
  return d;
}

static void descendFull(void){
  for(;;){ int bd=0,bi=-1;
    for(int i=1;i<=N;i++){ int d=deltaE(i); if(d<bd){bd=d;bi=i;} }
    if(bi<0)break; doFlip(bi);
  }
}
static void descendPair(void){
  for(;;){ int bd=0,bi=-1;
    for(int i=1;i<=N/2;i++){ int d=pairDelta(i,0); if(d<bd){bd=d;bi=i;} }
    if(bi<0)break; pairDelta(bi,1);
  }
}
static void randomInit(void){ for(int i=1;i<=N;i++) a[i]=(rnd64()&1)?1:-1; }
static void perturbFromBest(int cnt){
  memcpy(a,best,sizeof(a));
  for(int t=0;t<cnt;t++){ int i=1+rndn(N); a[i]=-a[i]; }
}
static int tabu[N+2];

/* tabu search in given space, returns best E found; state left at best */
static long long tabuSearch(int skew,int maxIter){
  long long runBest=E;
  memset(tabu,0,sizeof(tabu));
  int nmoves = skew? N/2 : N;
  int iter=0;
  int tlo = skew? 6 : 12, thi = skew? 12 : 26;
  for(int s=0;s<maxIter;s++){
    int bd=INT_MAX,bi=-1;
    for(int i=1;i<=nmoves;i++){
      int d = skew?pairDelta(i,0):deltaE(i);
      if(tabu[i]>iter && !(E+d<runBest)) continue;
      if(d<bd){bd=d;bi=i;}
    }
    if(bi<0){ memset(tabu,0,sizeof(tabu)); iter++; continue; }
    if(skew) pairDelta(bi,1); else doFlip(bi);
    tabu[bi]=iter+tlo+rndn(thi-tlo+1);
    iter++;
    if(E<runBest) runBest=E;
  }
  return runBest;
}

int main(int argc,char**argv){
  unsigned long long seed=strtoull(argv[1],0,10);
  double tlimit=atof(argv[2]);
  int skewMode=atoi(argv[3]);
  outfile=argv[4];
  rs=seed*2654435761ULL+88172645463325252ULL; if(!rs)rs=1; for(int i=0;i<10;i++) rnd64();
  tstart=now();
  randomInit();
  if(argc>5){
    FILE*f=fopen(argv[5],"r"); if(f){ int i=1,ch; while((ch=fgetc(f))!=EOF && i<=N){ if(ch=='+'){a[i]=1;i++;} else if(ch=='-'){a[i]=-1;i++;} } fclose(f); }
  }
  initC(); bestE=E; memcpy(best,a,sizeof(a)); saveBest();

  int it=0;
  while(now()-tstart<tlimit){
    it++;
    int op = rndn(100);
    if(skewMode==0){
      if(op<25){ randomInit(); initC(); descendFull(); saveBest(); }
      else if(op<85){ perturbFromBest(2+rndn(12)); initC(); descendFull(); saveBest();
                      if(E<=bestE+ (long long)(0.03*bestE)){ tabuSearch(0, 60+rndn(200)); descendFull(); saveBest(); } }
      else { randomInit(); initC(); tabuSearch(0, 200+rndn(800)); descendFull(); saveBest(); }
    } else {
      if(op<25){ randomInit(); for(int i=1;i<=N/2;i++) a[N+1-i]=((i&1)?-1:1)*a[i]; initC(); descendPair(); saveBest(); }
      else if(op<85){ perturbFromBest(2+rndn(10)); for(int i=1;i<=N/2;i++) a[N+1-i]=((i&1)?-1:1)*a[i]; initC(); descendPair(); saveBest();
                      if(E<=bestE+(long long)(0.03*bestE)){ tabuSearch(1, 60+rndn(200)); descendPair(); saveBest(); } }
      else { randomInit(); for(int i=1;i<=N/2;i++) a[N+1-i]=((i&1)?-1:1)*a[i]; initC(); tabuSearch(1, 300+rndn(1200)); descendPair(); saveBest(); }
    }
  }
  fprintf(stderr,"done it=%d bestE=%lld\n",it,bestE);
  return 0;
}
