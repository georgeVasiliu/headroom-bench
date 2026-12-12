#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#define N 178
#define PAD 256
static int bp_arr[2*PAD+N+8];
static int *bp=bp_arr+PAD;
static int a[N+2]; static int C[N]; static long long E;
static unsigned long long rs=13579;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static long long fullE(void){ long long e=0; for(int k=1;k<N;k++){int s=0;for(int i=1;i+k<=N;i++)s+=a[i]*a[i+k];C[k]=s;e+=(long long)s*s;} return e; }
static inline int deltaOf(int i){ int ai=bp[i]; int d=0; for(int k=1;k<N;k++){ int t=ai*(bp[i-k]+bp[i+k]); d+=t*(t-C[k]); } return 4*d; }
static inline void applyFlip(int i,int d){ int ai=bp[i]; for(int k=1;k<N;k++){ C[k]+= -2*ai*(bp[i-k]+bp[i+k]); } bp[i]=-ai; a[i]=-ai; E+=d; }
int main(){
  long long bestall=1LL<<60; double sum=0; int nr=0;
  for(int r=0;r<3000;r++){
    memset(bp_arr,0,sizeof bp_arr);
    for(int i=1;i<=N;i++){a[i]=(rnd()&1)?1:-1;bp[i]=a[i];}
    E=fullE();
    for(;;){
      int bi=-1,bd=0;
      for(int i=1;i<=N;i++){ int d=deltaOf(i); if(d<bd){bd=d;bi=i;} }
      if(bi<0) break;
      applyFlip(bi,bd);
    }
    if(E<bestall)bestall=E; sum+=E; nr++;
  }
  printf("random-restart steepest descent: best=%lld avg=%f\n",bestall,sum/nr);
  /* all ones check */
  memset(bp_arr,0,sizeof bp_arr);
  for(int i=1;i<=N;i++){a[i]=1;bp[i]=1;}
  printf("all ones E=%lld (expect 1864105)\n",fullE());
  return 0;
}
