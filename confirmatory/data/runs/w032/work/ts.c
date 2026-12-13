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

/* pair (skew) mode: flip i and m=N+1-i */
static inline int pairDelta(int i,int apply){
  int m=N+1-i; int am=a[m], ai=a[i];
  int dmax=i-1; if(m-1>dmax)dmax=m-1; if(N-i>dmax)dmax=N-i; if(N-m>dmax)dmax=N-m;
  int d=0;
  for(int k=1;k<=dmax;k++){
    int c=C[k];
    int nc=c-2*ai*( (i-k>=1?a[i-k]:0)+(i+k<=N?a[i+k]:0) ) -2*am*( (m-k>=1?a[m-k]:0)+(m+k<=N?a[m+k]:0) );
    if(k==m-i) nc+=4*ai*am;
    d+=(nc-c)*(nc+c);
    if(apply){ E+=(long long)(nc-c)*(nc+c); C[k]=nc; }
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
static void perturbFromBest(int cnt){ memcpy(a,best,sizeof(a)); for(int t=0;t<cnt;t++){ int i=1+rndn(N); a[i]=-a[i]; } }

int main(int argc,char**argv){
  unsigned long long seed=strtoull(argv[1],0,10);
  int mode=atoi(argv[2]);
  double tlimit=atof(argv[3]);
  int tenureBase=atoi(argv[4]);
  int stallMul=atoi(argv[5]);
  outfile=argv[6];
  rs=seed*2654435761ULL+88172645463325252ULL; if(!rs)rs=1; for(int i=0;i<10;i++) rnd64();
  tstart=now();
  /* optional seed file */
  if(argc>7){
    FILE*f=fopen(argv[7],"r"); if(f){ int i=1; int ch; while((ch=fgetc(f))!=EOF && i<=N){ if(ch=='+'){a[i]=1;i++;} else if(ch=='-'){a[i]=-1;i++;} } fclose(f); }
  } else randomInit();
  initC(); bestE=E; memcpy(best,a,sizeof(a)); saveBest();

  int nmoves = (mode==0)? N : N/2;
  static int tabu[N+2];
  long long iters=0;
  while(now()-tstart < tlimit){
    /* start a run */
    if(iters==0) { }
    else if((iters)%1==0){ /* restart strategy */ }
    /* initial: random or from best */
    if(bestE<(1LL<<59) && (rnd64()&1)) perturbFromBest(4+rndn(8)); else randomInit();
    if(mode==1){ for(int i=1;i<=N/2;i++) a[N+1-i]=((i&1)?-1:1)*a[i]; }
    initC();
    if(mode==0) descendFull(); else descendPair();
    saveBest();
    memset(tabu,0,sizeof(tabu));
    int iter=0, lastImp=0;
    long long runBest=E;
    int tenureLo=tenureBase, tenureHi=tenureBase+tenureBase/2+1;
    int stall=(int)(stallMul*nmoves);
    while(iter-lastImp < stall){
      if(now()-tstart >= tlimit) break;
      int bd=INT_MAX, bi=-1;
      for(int i=1;i<=nmoves;i++){
        int d = (mode==0)?deltaE(i):pairDelta(i,0);
        int isTabu = tabu[i]>iter;
        if(isTabu && !(E+d<runBest)) continue;
        if(d<bd){bd=d;bi=i;}
      }
      if(bi<0){ /* all tabu: clear */ memset(tabu,0,sizeof(tabu)); iter++; continue; }
      if(mode==0) doFlip(bi); else pairDelta(bi,1);
      tabu[bi]=iter+tenureLo+rndn(tenureHi-tenureLo+1);
      iter++; iters++;
      if(E<runBest){ runBest=E; lastImp=iter; saveBest(); }
    }
    if(mode==0) descendFull(); else descendPair();
    saveBest();
  }
  fprintf(stderr,"done iters=%lld bestE=%lld\n",iters,bestE);
  return 0;
}
