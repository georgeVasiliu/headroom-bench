#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXN 256
static int N=178; static int a[MAXN],C[MAXN],pad[3*MAXN+8];
#define PB (pad+MAXN+2)
static unsigned long long rs=12345;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndint(int n){return (int)(rnd()%(unsigned)n);}
static long long E;
static void set_seq(void){for(int i=0;i<3*MAXN+8;i++)pad[i]=0;for(int i=0;i<N;i++)PB[i]=a[i];
 for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;} E=0;for(int k=1;k<N;k++)E+=(long long)C[k]*C[k];}
static long long recompute(void){long long e=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];e+=(long long)c*c;}return e;}
static void compute_deltas(int*delta){for(int i=0;i<N;i++)delta[i]=0;
 for(int k=1;k<N;k++){int c=C[k];int c4=-4*c;const int*pl=PB-k;const int*pr=PB+k;
  for(int i=0;i<N;i++){int s=pl[i]+pr[i];delta[i]+=c4*a[i]*s+4*s*s;}}}
static void apply_flip(int i,int delta){int ai=a[i];for(int k=1;k<N;k++){int s=PB[i-k]+PB[i+k];C[k]+=-2*ai*s;}a[i]=-ai;PB[i]=-ai;E+=delta;}
int main(void){
  int delta[MAXN]; int bad=0;
  for(int trial=0;trial<200;trial++){
    for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1;
    set_seq();
    for(int it=0;it<300;it++){
      compute_deltas(delta);
      // check all deltas
      for(int i=0;i<N;i++){
        a[i]=-a[i]; long long e2=recompute(); a[i]=-a[i];
        if(e2-E!=delta[i]){printf("delta mismatch i=%d %lld vs %d\n",i,e2-E,delta[i]);bad=1;break;}
      }
      if(bad)break;
      int bi=rndint(N);
      apply_flip(bi,delta[bi]);
      if(E!=recompute()){printf("E mismatch %lld vs %lld\n",E,recompute());bad=1;break;}
    }
    if(bad)break;
  }
  printf(bad?"FAIL\n":"ALL OK\n");
  return 0;
}
