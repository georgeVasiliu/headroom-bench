#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>
#define N 178
#define PAD 256
static int bp_arr[2*PAD+N+8];
static int *bp=bp_arr+PAD;
static int a[N+2]; static int C[N]; static long long E;
static unsigned long long rs=777;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)((rnd()>>11)%(unsigned)m); }
static long long fullE(void){ long long e=0; for(int k=1;k<N;k++){int s=0;for(int i=1;i+k<=N;i++)s+=a[i]*a[i+k];C[k]=s;e+=(long long)s*s;} return e; }
static inline int deltaOf(int i){ int ai=bp[i]; int d=0; for(int k=1;k<N;k++){ int t=ai*(bp[i-k]+bp[i+k]); d+=t*(t-C[k]); } return 4*d; }
static inline void rawFlip(int i){ int ai=bp[i]; for(int k=1;k<N;k++){ C[k]+= -2*ai*(bp[i-k]+bp[i+k]); } bp[i]=-ai; a[i]=-ai; }
/* build sequence from 90 free bits */
static int f[91];
static void buildFromFree(void){
  memset(bp_arr,0,sizeof bp_arr);
  for(int i=1;i<=90;i++){ a[i]=f[i]; bp[i]=f[i]; }
  for(int p=91;p<=178;p++){ int i=p-90; int v=((i&1)?-1:1)*f[90-i]; a[p]=v; bp[p]=v; }
  E=fullE();
}
static void freeFromSeq(void){ for(int i=1;i<=90;i++) f[i]=a[i]; }
int main(int argc,char**argv){
  double tlim=atof(argv[1]);
  clock_t t0=clock();
  long long best=1LL<<60, sumrand=0; int nr=0;
  long long firstRand=0;
  while((double)(clock()-t0)<tlim*CLOCKS_PER_SEC){
    for(int i=1;i<=90;i++) f[i]=(rnd()&1)?1:-1;
    buildFromFree();
    if(nr==0) firstRand=E;
    sumrand+=E; nr++;
    /* steepest descent over the 90 pair-moves */
    for(;;){
      int bj=-1, bd=0;
      for(int j=1;j<=90;j++){
        int k2=180-j;
        int d1=deltaOf(j);
        if(k2>=91&&k2<=178&&k2!=j){ rawFlip(j); int d2=deltaOf(k2); rawFlip(j); if(d1+d2<bd){bd=d1+d2;bj=j;} }
        else { if(d1<bd){bd=d1;bj=j;} }
      }
      if(bj<0) break;
      int k2=180-bj;
      if(k2>=91&&k2<=178&&k2!=bj){ rawFlip(bj); rawFlip(k2); }
      else rawFlip(bj);
      E+=bd;
    }
    if(E<best)best=E;
  }
  printf("skew-family: restarts=%d best=%lld avgrand=%f firstrand=%lld\n",nr,best,(double)sumrand/nr,firstRand);
  return 0;
}
