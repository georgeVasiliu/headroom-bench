#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define N 178
#define M (N/2)
static int a[N],P[3*N],C[N]; static long E;
static uint64_t rs=999;
static inline uint64_t rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static void sync_pad(void){memset(P,0,sizeof(P));for(int i=0;i<N;i++)P[N+i]=a[i];}
static void recompute(void){E=0;for(int k=1;k<N;k++){long c=0;for(int i=0;i<N-k;i++)c+=(long)a[i]*a[i+k];C[k]=(int)c;E+=c*c;}}
static inline void pair_dc(int p,int k,int ap,int am,int*out){int s=ap*(P[N+p+k]+P[N+p-k])+am*(P[N+N-1-p+k]+P[N+N-1-p-k]);if(k==N-1-2*p)s-=2*ap*am;*out=-2*s;}
static void skew_deltas(long*delta){for(int p=0;p<M;p++)delta[p]=0;for(int p=0;p<M;p++){int ap=a[p],am=a[N-1-p];long tot=0;for(int k=2;k<N;k+=2){int dc;pair_dc(p,k,ap,am,&dc);int c=C[k];tot+=2L*c*dc+(long)dc*dc;}delta[p]=tot;}}
static void apply_pair_flip(int p){int m=N-1-p;int ap=a[p],am=a[m];for(int k=2;k<N;k+=2){int dc;pair_dc(p,k,ap,am,&dc);if(dc){E+=2L*C[k]*dc+(long)dc*dc;C[k]+=dc;}}a[p]=-ap;a[m]=-am;P[N+p]=a[p];P[N+m]=a[m];}
int main(){
  long delta[M];
  for(int t=0;t<200;t++){
    for(int p=0;p<M;p++)a[p]=(rnd()&1)?1:-1;
    for(int p=0;p<M;p++)a[N-1-p]=((p+1)&1)?-a[p]:a[p];
    sync_pad();recompute();
    /* check odd C zero */
    for(int k=1;k<N;k+=2) if(C[k]!=0){printf("odd C nonzero k=%d c=%d\n",k,C[k]);return 1;}
    for(int step=0;step<20;step++){
      skew_deltas(delta);
      int p=rnd()%M;
      long pred=E+delta[p];
      apply_pair_flip(p);
      long e=0; for(int k=1;k<N;k++){long c=0;for(int i=0;i<N-k;i++)c+=(long)a[i]*a[i+k];e+=c*c;}
      if(e!=pred||e!=E){printf("MISMATCH skew p=%d pred=%ld real=%ld E=%ld\n",p,pred,e,E);return 1;}
      for(int k=1;k<N;k+=2) if(C[k]!=0){printf("odd C nonzero after k=%d\n",k);return 1;}
    }
  }
  printf("skew OK\n");
  return 0;
}
