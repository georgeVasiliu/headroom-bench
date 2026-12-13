#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 178
#define NN (3*N)
static int ap[NN]; static int C[N]; static long long E;
static unsigned long long rs;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd()%(unsigned)n); }
static void compute_all(void){int i,k;long long e=0;for(k=1;k<N;k++){int c=0;for(i=0;i+k<N;i++)c+=ap[N+i]*ap[N+i+k];C[k]=c;e+=(long long)c*c;}E=e;}
static inline long long eval_dE(int i){const int*p=ap+N+i;int s=-2*p[0];long long dE=0;int k;for(k=1;k<N;k++){int d=s*(p[k]+p[-k]);if(d)dE+=(long long)d*(2*C[k]+d);}return dE;}
static inline void apply_flip(int i){int*p=ap+N+i;int s=-2*p[0];int k;long long dE=0;for(k=1;k<N;k++){int d=s*(p[k]+p[-k]);if(d){dE+=(long long)d*(2*C[k]+d);C[k]+=d;}}p[0]=-p[0];E+=dE;}
int main(int argc,char**argv){
  rs=atoll(argv[1])*6364136223846793005ULL+1; {int i;for(i=0;i<50;i++)rnd();}
  int iters=atoi(argv[2]); long long best=1LL<<62; long long sum=0; int hist[20]={0};
  for(int r=0;r<iters;r++){
    memset(ap,0,sizeof(ap)); for(int i=0;i<N;i++) ap[N+i]=(rnd()&1)?1:-1;
    compute_all();
    for(;;){int bi=-1;long long bd=0;for(int i=0;i<N;i++){long long d=eval_dE(i);if(d<bd){bd=d;bi=i;}} if(bi<0)break; apply_flip(bi);}
    if(E<best)best=E; sum+=E; hist[(E/200<20)?E/200:19]++;
  }
  printf("descents=%d best=%lld avg=%lld\n",iters,best,sum/iters);
  for(int i=0;i<20;i++) if(hist[i]) printf("%d00:%d ",i,hist[i]); printf("\n");
  return 0;
}
