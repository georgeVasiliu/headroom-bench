#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int x[N+1];
static int off[N+2], M[N+1];
static int *S;
static int ndiv[N+1];
static int divs[N+1][32];
static long long E, bestE;
static int bestx[N+1];
static unsigned long long rngs;
static inline unsigned long long rnd64(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline double rnd01(){ return (rnd64()>>11)*(1.0/9007199254740992.0); }
static inline int rndi(int n){ return (int)(rnd64()%(unsigned long long)n); }
static double tstart;

static void build(void){
  int tot=0;
  for(int d=1;d<=N;d++){ M[d]=N/d; off[d]=tot; tot+=M[d]; }
  off[N+1]=tot;
  S=malloc(sizeof(int)*tot);
  for(int i=1;i<=N;i++) ndiv[i]=0;
  for(int d=1;d<=N;d++) for(int k=1;k<=M[d];k++){ int i=d*k; divs[i][ndiv[i]++]=d; }
}
static void computeE(void){
  E=0;
  for(int d=1;d<=N;d++){
    int t=0;
    for(int m=1;m<=M[d];m++){ t+=x[d*m]; S[off[d]+m-1]=t; E+=(long long)t*t; }
  }
}
static long long doflip(int i){
  int delta=-2*x[i];
  long long de=0;
  for(int j=0;j<ndiv[i];j++){
    int d=divs[i][j]; int k=i/d; int base=off[d];
    for(int m=k;m<=M[d];m++){
      int s=S[base+m-1];
      de += (long long)(2*delta*s + delta*delta);
      S[base+m-1]=s+delta;
    }
  }
  x[i]=-x[i];
  E+=de;
  return de;
}
static void savebest(void){
  FILE*f=fopen("best.txt","w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  fprintf(stderr,"E=%lld t=%.1f\n",bestE,(double)clock()/CLOCKS_PER_SEC-tstart);
}
static void updbest(void){
  if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); savebest(); }
}
int main(int argc,char**argv){
  double tlimit=atof(argv[1]); double T0=atof(argv[2]); double T1=atof(argv[3]);
  long long iters=atoll(argv[4]); rngs=atoll(argv[5])*2654435761ULL+88172645463325252ULL;
  tstart=(double)clock()/CLOCKS_PER_SEC;
  build();
  bestE=1LL<<60;
  int perm[N+1];
  for(int i=1;i<=N;i++) perm[i]=i;
  int run=0;
  while(1){
    run++;
    // random init
    for(int i=1;i<=N;i++) x[i]= (rnd64()&1)?1:-1;
    computeE(); updbest();
    double T=T0;
    double cool=pow(T1/T0, 1.0/(double)iters);
    for(long long it=0; it<iters; it++){
      int i=rndi(N)+1;
      // compute de without applying: use doflip then revert if rejected
      long long de=doflip(i);
      if(de>0 && rnd01() >= exp(-(double)de/T)) doflip(i); // revert
      else if(de<=0) { if(E<bestE) updbest(); }
      T*=cool;
      if((it&1023)==0 && (double)clock()/CLOCKS_PER_SEC-tstart>tlimit){ updbest(); return 0; }
    }
    // descend
    for(int rep=0;rep<200;rep++){
      int ch=0;
      for(int i=1;i<=N;i++){ int j=rndi(N)+1; int t=perm[i];perm[i]=perm[j];perm[j]=t; }
      for(int i=1;i<=N;i++){ long long de=doflip(perm[i]); if(de>=0) doflip(perm[i]); else ch=1; }
      updbest();
      if(!ch) break;
      if((double)clock()/CLOCKS_PER_SEC-tstart>tlimit){ return 0; }
    }
    if((double)clock()/CLOCKS_PER_SEC-tstart>tlimit){ return 0; }
  }
}
