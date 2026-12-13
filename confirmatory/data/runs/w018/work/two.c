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
static unsigned long long rs=24680;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)((rnd()>>11)%(unsigned)m); }
static long long fullE(void){ long long e=0; for(int k=1;k<N;k++){int s=0;for(int i=1;i+k<=N;i++)s+=a[i]*a[i+k];C[k]=s;e+=(long long)s*s;} return e; }
static inline int deltaOf(int i){ int ai=bp[i]; int d=0; for(int k=1;k<N;k++){ int t=ai*(bp[i-k]+bp[i+k]); d+=t*(t-C[k]); } return 4*d; }
static inline void rawFlip(int i){ int ai=bp[i]; for(int k=1;k<N;k++){ C[k]+= -2*ai*(bp[i-k]+bp[i+k]); } bp[i]=-ai; a[i]=-ai; }
int main(int argc,char**argv){
  double tlim=atof(argv[1]);
  int mode=atoi(argv[2]);
  clock_t t0=clock();
  long long best=1LL<<60, sum=0; int nr=0;
  while((double)(clock()-t0)<tlim*CLOCKS_PER_SEC){
    memset(bp_arr,0,sizeof bp_arr);
    for(int i=1;i<=N;i++){a[i]=(rnd()&1)?1:-1;bp[i]=a[i];}
    E=fullE();
    int rounds=0;
    for(;;){
      /* 1-flip steepest descent */
      for(;;){ int bi=-1,bd=0; for(int i=1;i<=N;i++){int d=deltaOf(i); if(d<bd){bd=d;bi=i;}}
               if(bi<0)break; rawFlip(bi); E+=bd; }
      if(mode==1) break;
      /* 2-flip scan: best pair */
      int bi=-1,bj=-1; int bd=0;
      for(int i=1;i<=N;i++){
        int d1=deltaOf(i); rawFlip(i);
        for(int j=i+1;j<=N;j++){ int d2=deltaOf(j); if(d1+d2<bd){bd=d1+d2;bi=i;bj=j;} }
        rawFlip(i);
      }
      if(bi<0) break;
      rawFlip(bi); rawFlip(bj); E+=bd;
      rounds++;
    }
    if(E<best)best=E; sum+=E; nr++;
  }
  printf("mode=%d restarts=%d best=%lld avg=%f\n",mode,nr,best,(double)sum/nr);
  return 0;
}
