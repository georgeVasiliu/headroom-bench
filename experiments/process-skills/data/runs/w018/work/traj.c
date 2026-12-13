#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#define N 178
#define PAD 256
static int bp_arr[2*PAD+N+8];
static int *bp=bp_arr+PAD;
static int a[N+2]; static int C[N]; static long long E;
static unsigned long long rs=987654321;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)((rnd()>>11)%(unsigned)m); }
static long long fullE(void){ long long e=0; for(int k=1;k<N;k++){int s=0;for(int i=1;i+k<=N;i++)s+=a[i]*a[i+k];C[k]=s;e+=(long long)s*s;} return e; }
static inline int deltaOf(int i){ int ai=bp[i]; int d=0; for(int k=1;k<N;k++){ int t=ai*(bp[i-k]+bp[i+k]); d+=t*(t-C[k]); } return 4*d; }
static inline void applyFlip(int i,int d){ int ai=bp[i]; for(int k=1;k<N;k++){ C[k]+= -2*ai*(bp[i-k]+bp[i+k]); } bp[i]=-ai; a[i]=-ai; E+=d; }
int main(int argc,char**argv){
  int tbase=atoi(argv[1]),trange=atoi(argv[2]);
  memset(bp_arr,0,sizeof bp_arr);
  for(int i=1;i<=N;i++){a[i]=(rnd()&1)?1:-1;bp[i]=a[i];}
  E=fullE();
  static int tabu[N+2];
  long long best=E;
  printf("start E=%lld\n",E);
  for(long long step=1; step<=400000; step++){
    int bi=-1,bd=INT_MAX;
    for(int i=1;i<=N;i++){ int d=deltaOf(i); if(tabu[i]>step) continue; if(d<bd){bd=d;bi=i;} }
    applyFlip(bi,bd); tabu[bi]=step+tbase+rndint(trange);
    if(E<best)best=E;
    if(step==1||step==10||step==100||step==1000||step==5000||step==10000||step==20000||step==50000||step==100000||step==200000||step==400000)
      printf("step %lld E=%lld best=%lld\n",step,E,best);
  }
  return 0;
}
