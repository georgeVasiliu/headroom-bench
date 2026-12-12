#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <limits.h>
#define N 178
#define M (3*N)
static int16_t a[N]; static int32_t C[N]; static int16_t A[M]; static int E;
static unsigned long long rs;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>32); }
static void compute(void){ E=0; for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+= a[i]*a[i+k]; C[k]=c; E+=c*c;} for(int i=0;i<N;i++) A[i+N]=a[i]; }
static inline void doflip(int j){ int aj=a[j]; for(int k=1;k<N;k++){ int t=A[j+k+N]+A[j-k+N]; int d=-2*aj*t; E += d*(2*C[k]+d); C[k]+=d;} a[j]=-aj; A[j+N]=-aj; }
static inline int deltaE(int j){ int aj=a[j]; int dE=0; for(int k=1;k<N;k++){ int t=A[j+k+N]+A[j-k+N]; int d=-2*aj*t; dE += d*(2*C[k]+d);} return dE; }
int main(int argc,char**argv){
  long long seed=argc>1?atoll(argv[1]):1;
  long long maxiter=argc>2?atoll(argv[2]):500000;
  int tlo=argc>3?atoi(argv[3]):10, thi=argc>4?atoi(argv[4]):14;
  rs=seed*2862933555777941757ULL+3037000493ULL; if(!rs)rs=88172645463325252ULL; for(int i=0;i<100;i++)rnd();
  for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
  compute();
  int bestE=E; static int tabu[N];
  for(int i=0;i<N;i++)tabu[i]=0;
  int bj,bd;
  for(long long iter=1;iter<=maxiter;iter++){
    bj=-1; bd=INT_MAX;
    for(int j=0;j<N;j++){ int dE=deltaE(j); if(tabu[j]>iter && !(E+dE<bestE))continue; if(dE<bd){bd=dE;bj=j;} else if(dE==bd&&(rnd()&1)){bj=j;} }
    doflip(bj); tabu[bj]=(int)iter+tlo+(int)(rnd()%(unsigned)(thi-tlo+1));
    if(E<bestE){ bestE=E; if(bestE<1800) fprintf(stderr,"it=%lld E=%d\n",iter,bestE); }
  }
  printf("seed=%lld iters=%lld tlo=%d thi=%d bestE=%d F=%.3f\n",seed,maxiter,tlo,thi,bestE,31684.0/(2*bestE));
  return 0;
}
