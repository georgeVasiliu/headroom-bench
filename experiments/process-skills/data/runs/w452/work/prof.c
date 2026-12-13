#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include <immintrin.h>
#define N 178
#define OFF 256
#define ASZ (OFF + 2*N + 128)
static float A[ASZ],C[N+16],T[N+16],U[N+16],base_[N];
static int a[N],tabu[N];
static unsigned long long rs=12345;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned long long)m); }
static inline void compute_U(void){
  for(int j0=0;j0<N;j0+=16){
    __m512 acc=_mm512_setzero_ps();
    const float *b=&A[OFF+j0];
    int kp=N-1-j0, km=j0+15; if(km>N-1) km=N-1;
    for(int k=1;k<=kp;k++) acc=_mm512_fmadd_ps(_mm512_set1_ps(C[k]),_mm512_loadu_ps(b+k),acc);
    for(int k=1;k<=km;k++) acc=_mm512_fmadd_ps(_mm512_set1_ps(C[k]),_mm512_loadu_ps(b-k),acc);
    _mm512_storeu_ps(&U[j0],acc);
  }
}
int main(int argc,char**argv){
  int mode=atoi(argv[1]); long long IT=atoll(argv[2]);
  for(int i=0;i<N;i++) a[i]=rnd(2)?1:-1;
  for(int i=0;i<ASZ;i++) A[i]=0;
  for(int i=0;i<N;i++) A[OFF+i]=(float)a[i];
  for(int k=0;k<N;k++){C[k]=(float)(k?1:0);}
  for(int j=0;j<N;j++){T[j]=0;base_[j]=100;}
  double t0=(double)clock()/CLOCKS_PER_SEC;
  for(long long it=1;it<=IT;it++){
    if(mode&1) compute_U();
    int bj=-1; long long bE=0; float bd=1e30f;
    if(mode&2){
      for(int j=0;j<N;j++){
        float d=-4.0f*(float)a[j]*U[j]+4.0f*(base_[j]+2.0f*T[j]);
        long long nE=(long long)lroundf(d);
        if(tabu[j]>(int)it && nE>=1000) continue;
        if(nE<bE||bj<0){ bj=j; bE=nE; bd=d; }
      }
    } else bj=(int)(it%N);
    int p=bj,ap=a[p];
    if(mode&4) for(int k=1;k<N;k++) C[k]+=-2.0f*(float)ap*(A[OFF+p+k]+A[OFF+p-k]);
    if(mode&8) for(int j=0;j<N;j++){ if(j!=p) T[j]-=2.0f*(float)ap*A[OFF+2*j-p]; }
    A[OFF+p]=(float)(-ap); a[p]=-ap;
    tabu[p]=(int)(it+10+rnd(10));
  }
  double t=(double)clock()/CLOCKS_PER_SEC-t0;
  fprintf(stderr,"mode=%d iters=%lld time=%.3f ns/iter=%.1f\n",mode,IT,t,t*1e9/IT);
  return 0;
}
