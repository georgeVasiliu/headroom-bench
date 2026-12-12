#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 178
#define PAD 256
static int bp_arr[2*PAD+N+8];
static int *bp=bp_arr+PAD;
static int a[N+2]; static int C[N]; static long long E;
static unsigned long long rs=12345;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static long long fullE(void){ long long e=0; for(int k=1;k<N;k++){int s=0;for(int i=1;i+k<=N;i++)s+=a[i]*a[i+k];C[k]=s;e+=(long long)s*s;} return e; }
static inline int deltaOf(int i){ int ai=bp[i]; int d=0; for(int k=1;k<N;k++){ int t=ai*(bp[i-k]+bp[i+k]); d+=t*(t-C[k]); } return 4*d; }
static inline void applyFlip(int i,int d){ int ai=bp[i]; for(int k=1;k<N;k++){ C[k]+= -2*ai*(bp[i-k]+bp[i+k]); } bp[i]=-ai; a[i]=-ai; E+=d; }
int main(){
  memset(bp_arr,0,sizeof bp_arr);
  for(int i=1;i<=N;i++){a[i]=(rnd()&1)?1:-1;bp[i]=a[i];}
  E=fullE();
  int bad=0;
  for(int trial=0;trial<20000;trial++){
    int i=1+(int)(rnd()%N);
    int d=deltaOf(i);
    applyFlip(i,d);
    long long f=fullE();
    if(f!=E){ printf("MISMATCH trial %d pos %d E=%lld full=%lld\n",trial,i,E,f); bad=1; break; }
  }
  printf(bad?"BAD\n":"OK E=%lld\n",E);
  return 0;
}
