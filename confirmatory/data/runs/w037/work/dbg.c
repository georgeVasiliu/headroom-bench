#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define N 178
#define M (N/2)
static int a[N],P[3*N],C[N]; static long E;
static uint64_t rs=12345;
static inline uint64_t rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static void sync_pad(void){memset(P,0,sizeof(P));for(int i=0;i<N;i++)P[N+i]=a[i];}
static void recompute(void){E=0;for(int k=1;k<N;k++){long c=0;for(int i=0;i<N-k;i++)c+=(long)a[i]*a[i+k];C[k]=(int)c;E+=c*c;}}
static void compute_deltas(long*delta){for(int j=0;j<N;j++)delta[j]=0;const int*base=P+N;for(int k=1;k<N;k++){int c=C[k];const int*m=base-k,*p=base+k;for(int j=0;j<N;j++){int s=m[j]+p[j];delta[j]+=4*s*s-4*base[j]*s*c;}}}
static void apply_flip(int j){int aj=a[j];const int*m=P+N+j;for(int k=1;k<N;k++){int s=m[-k]+m[k];if(s){int dc=-2*aj*s;E+=2L*C[k]*dc+(long)dc*dc;C[k]+=dc;}}a[j]=-aj;P[N+j]=a[j];}
int main(){
  long delta[N];
  for(int t=0;t<300;t++){
    for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1;
    sync_pad();recompute();
    long E0=E; int C0[N]; memcpy(C0,C,sizeof(C));
    for(int step=0;step<20;step++){
      compute_deltas(delta);
      int j=rnd()%N;
      long pred=E+delta[j];
      apply_flip(j);
      long real; { long e=0; for(int k=1;k<N;k++){long c=0;for(int i=0;i<N-k;i++)c+=(long)a[i]*a[i+k]; e+=c*c;} real=e; }
      if(real!=pred||real!=E){printf("MISMATCH full j=%d pred=%ld real=%ld E=%ld\n",j,pred,real,E);return 1;}
    }
  }
  printf("full deltas OK\n");
  return 0;
}
