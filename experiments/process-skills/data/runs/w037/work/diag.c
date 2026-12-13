#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 178
static int a[N],P[3*N],C[N]; static long E;
static uint64_t rs=777;
static inline uint64_t rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndint(int k){return (int)(rnd()%(uint64_t)k);}
static void sync_pad(void){memset(P,0,sizeof(P));for(int i=0;i<N;i++)P[N+i]=a[i];}
static void recompute(void){E=0;for(int k=1;k<N;k++){long c=0;for(int i=0;i<N-k;i++)c+=(long)a[i]*a[i+k];C[k]=(int)c;E+=c*c;}}
static void compute_deltas(long*delta){for(int j=0;j<N;j++)delta[j]=0;const int*base=P+N;for(int k=1;k<N;k++){int c=C[k];const int*m=base-k,*p=base+k;for(int j=0;j<N;j++){int s=m[j]+p[j];delta[j]+=4*s*s-4*base[j]*s*c;}}}
static void apply_flip(int j){int aj=a[j];const int*m=P+N+j;for(int k=1;k<N;k++){int s=m[-k]+m[k];if(s){int dc=-2*aj*s;E+=2L*C[k]*dc+(long)dc*dc;C[k]+=dc;}}a[j]=-aj;P[N+j]=a[j];}
int main(){
  long delta[N]; int tabu[N]; long bestE=1L<<60; int brk=0,its=0,imp=0;
  for(int r=0;r<50;r++){
    for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1; sync_pad(); recompute();
    memset(tabu,0,sizeof(tabu)); int lastImp=0;
    int it;
    for(it=1;it<200000;it++){
      compute_deltas(delta);
      int bj=-1; long bd=0; int ties=0;
      for(int j=0;j<N;j++){ int istab=tabu[j]>it; long nd=E+delta[j]; if(istab&&nd>=bestE) continue;
        if(bj<0||delta[j]<bd){bj=j;bd=delta[j];ties=1;} else if(delta[j]==bd){ties++; if(rndint(ties)==0)bj=j;} }
      if(bj<0){brk++;break;}
      apply_flip(bj); tabu[bj]=it+10+rndint(16);
      if(E<bestE){bestE=E;lastImp=it;imp++;}
      if(it-lastImp>20000) break;
    }
    its+=it;
    if(r==0) printf("restart0 iters=%d bestE=%ld\n",it,bestE);
  }
  printf("total its=%d brk=%d imp=%d bestE=%ld\n",its,brk,imp,bestE);
  return 0;
}
