#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 179
static int s[N];
static long long E;
static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int rndint(int m){ return (int)(rnd64()%(unsigned long long)m);}
static double now(void){ return (double)clock()/CLOCKS_PER_SEC; }
static long long evalE(int*a,int n){ long long e=0; for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];e+=(long long)c*c;} return e; }
/* build skew-symmetric 179 from free bits: free[0..88] for positions j and 178-j (c=(-1)^{j+1}), free[89] middle */
static void build(int*free){ for(int j=0;j<89;j++){ s[j]=free[j]; s[178-j]= (j%2==0? -free[j] : free[j]); } s[89]=free[89]; }
int main(int argc,char**argv){
  rs=1234567; for(int i=0;i<10;i++) rnd64();
  int free[90]; int a[178];
  /* part 1: random skew sequences */
  double bestE=(double)1e18, bestEa=(double)1e18, sumLoss=0; int cnt=0;
  for(int t=0;t<300;t++){
    for(int i=0;i<90;i++) free[i]=(rnd64()&1)?1:-1;
    build(free);
    long long es=evalE(s,179);
    long long best=1LL<<62;
    for(int d=0;d<179;d++){ int m=0; for(int i=0;i<179;i++){ if(i==d) continue; a[m++]=s[i]; } long long e=evalE(a,178); if(e<best)best=e; }
    if(es<bestE)bestE=(double)es;
    if(best<bestEa)bestEa=(double)best;
    sumLoss+=(double)(best-es); cnt++;
  }
  printf("random skew: min E(s)=%.0f min E(trunc)=%.0f avg loss=%.1f\n",bestE,bestEa,sumLoss/cnt);
  /* part 2: quick SA over free bits */
  double t0=now(); double budget=argc>1?atof(argv[1]):5.0;
  long long bsE=1LL<<62; int bestfree[90];
  long long rounds=0;
  while(now()-t0<budget){
    for(int i=0;i<90;i++) free[i]=(rnd64()&1)?1:-1;
    build(free); long long es=evalE(s,179);
    /* greedy descent on free vars */
    for(int it=0;it<20000;it++){
      int bj=-1; long long bd=0; int save[179]; memcpy(save,s,sizeof(s));
      for(int j=0;j<90;j++){
        free[j]=-free[j]; build(free); long long e2=evalE(s,179); free[j]=-free[j];
        if(e2-es<bd){bd=e2-es;bj=j;}
      }
      if(bj<0) break;
      free[bj]=-free[bj]; build(free); es=evalE(s,179);
    }
    if(es<bsE){ bsE=es; memcpy(bestfree,free,sizeof(free)); }
    rounds++;
  }
  printf("SA skew: best E(s)=%lld rounds=%lld\n",bsE,rounds);
  build(bestfree);
  long long best=1LL<<62; int bd_=0;
  for(int d=0;d<179;d++){ int m=0; for(int i=0;i<179;i++){ if(i==d) continue; a[m++]=s[i]; } long long e=evalE(a,178); if(e<best){best=e;bd_=d;} }
  printf("best skew E(s)=%lld -> trunc E=%lld (del %d)\n",bsE,best,bd_);
  return 0;
}
