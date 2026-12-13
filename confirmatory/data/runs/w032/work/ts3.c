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
/* two arbitrary flips */
static inline int deltaE2(int i,int j,int apply){
  int ai=a[i], aj=a[j]; int k0=j-i; int corr=4*ai*aj;
  int K=i-1; if(N-i>K)K=N-i; if(j-1>K)K=j-1; if(N-j>K)K=N-j;
  int d=0;
  for(int k=1;k<=K;k++){
    int t1=0,t2=0;
    if(i-k>=1)t1+=a[i-k]; if(i+k<=N)t1+=a[i+k];
    if(j-k>=1)t2+=a[j-k]; if(j+k<=N)t2+=a[j+k];
    int c=C[k]; int nc=c-2*ai*t1-2*aj*t2+((k==k0)?corr:0);
    d+=(nc-c)*(nc+c);
    if(apply){ E+=(long long)(nc-c)*(nc+c); C[k]=nc; }
  }
  if(apply){ a[i]=-ai; a[j]=-aj; }
  return d;
}
static void descendFull(void){
  for(;;){ int bd=0,bi=-1;
    for(int i=1;i<=N;i++){ int d=deltaE(i); if(d<bd){bd=d;bi=i;} }
    if(bi<0)break; doFlip(bi);
  }
}
static int descendPairs(int maxsteps){
  int steps=0;
  while(steps<maxsteps){
    int bd=0,bi=-1,bj=-1;
    for(int i=1;i<N;i++)for(int j=i+1;j<=N;j++){ int d=deltaE2(i,j,0); if(d<bd){bd=d;bi=i;bj=j;} }
    if(bi<0)break;
    deltaE2(bi,bj,1); steps++;
    descendFull();
  }
  return steps;
}
static void randomInit(void){ for(int i=1;i<=N;i++) a[i]=(rnd64()&1)?1:-1; }
static void perturbFromBest(int cnt){
  memcpy(a,best,sizeof(a));
  for(int t=0;t<cnt;t++){ int i=1+rndn(N); a[i]=-a[i]; }
}
static int tabu[N+2];
static void tabuSearch(int maxIter){
  long long runBest=E;
  memset(tabu,0,sizeof(tabu));
  int iter=0;
  for(int s=0;s<maxIter;s++){
    int bd=INT_MAX,bi=-1;
    for(int i=1;i<=N;i++){
      int d=deltaE(i);
      if(tabu[i]>iter && !(E+d<runBest)) continue;
      if(d<bd){bd=d;bi=i;}
    }
    if(bi<0){ memset(tabu,0,sizeof(tabu)); iter++; continue; }
    doFlip(bi);
    tabu[bi]=iter+10+rndn(18);
    iter++;
    if(E<runBest) runBest=E;
  }
}
int main(int argc,char**argv){
  unsigned long long seed=strtoull(argv[1],0,10);
  double tlimit=atof(argv[2]);
  outfile=argv[3];
  rs=seed*2654435761ULL+88172645463325252ULL; if(!rs)rs=1; for(int i=0;i<10;i++) rnd64();
  tstart=now();
  randomInit();
  if(argc>4){
    FILE*f=fopen(argv[4],"r"); if(f){ int i=1,ch; while((ch=fgetc(f))!=EOF && i<=N){ if(ch=='+'){a[i]=1;i++;} else if(ch=='-'){a[i]=-1;i++;} } fclose(f); }
  }
  initC(); bestE=E; memcpy(best,a,sizeof(a)); saveBest();
  /* first: pair descent on the seed */
  descendFull(); saveBest();
  if(now()-tstart<tlimit){ descendPairs(8); saveBest(); }
  int it=0;
  while(now()-tstart<tlimit){
    it++;
    int op=rndn(100);
    if(op<12){ randomInit(); initC(); descendFull(); saveBest(); }
    else if(op<50){ int k=2+rndn(14); perturbFromBest(k); initC(); descendFull(); saveBest();
      if(E<=bestE+(long long)(0.02*bestE)){ tabuSearch(50+rndn(300)); descendFull(); saveBest(); } }
    else if(op<80){ int k=16+rndn(50); perturbFromBest(k); initC(); descendFull(); saveBest();
      if(E<=bestE+(long long)(0.05*bestE)){ tabuSearch(100+rndn(600)); descendFull(); saveBest(); } }
    else if(op<92){ perturbFromBest(1+rndn(4)); initC(); descendPairs(3); descendFull(); saveBest(); }
    else { randomInit(); initC(); tabuSearch(500+rndn(2000)); descendFull(); saveBest(); }
  }
  fprintf(stderr,"done it=%d bestE=%lld\n",it,bestE);
  return 0;
}
