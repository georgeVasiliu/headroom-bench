#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#define N 650
static int16_t A[N][N]; static int32_t dq[N]; static int8_t x[N]; static int32_t Ai[N];
static uint64_t rs=99;
static inline uint64_t rnd(void){ uint64_t z=(rs+=0x9E3779B97F4A7C15ULL); z=(z^(z>>30))*0xBF58476D1CE4E5B9ULL; z=(z^(z>>27))*0x94D049BB133111EBULL; return z^(z>>31);}
static int64_t Ecur;
static int64_t energy_of(void){ int64_t e=0; for(int i=0;i<N;i++){ int32_t s=0; const int16_t*r=A[i]; for(int j=0;j<N;j++) s+=(int32_t)r[j]*x[j]; e+=(int64_t)x[i]*s;} return e;}
static void recompute(void){ for(int i=0;i<N;i++){ int32_t s=0; const int16_t*r=A[i]; for(int j=0;j<N;j++) s+=(int32_t)r[j]*x[j]; dq[i]=-x[i]*s+Ai[i]; } Ecur=energy_of(); }
static void flip(int i){ Ecur+=4*(int64_t)dq[i]; int xi=x[i]; x[i]=-xi; int32_t k=2*xi;
  int32_t old=dq[i]; for(int j=0;j<N;j++) dq[j]+=k*x[j]*A[i][j]; dq[i]=-old; }
int main(){
  for(int d=1;d<=N;d++){int L=N/d;for(int k=1;k<=L;k++){int i=k*d-1;for(int l=k;l<=L;l++){int w=L-l+1;int j=l*d-1;A[i][j]+=w;if(i!=j)A[j][i]+=w;}}}
  for(int i=0;i<N;i++) Ai[i]=A[i][i];
  for(int i=0;i<N;i++) x[i]=(rnd()&1)?1:-1;
  recompute(); printf("start %ld\n",(long)Ecur);
  for(int t=0;t<200;t++){ int i=rnd()%N; flip(i);
    if(t<5||t%50==0){ printf("t%d Ecur=%ld true=%ld dq0=%d\n",t,(long)Ecur,(long)energy_of(),dq[0]); } }
  // check dq correctness
  recompute(); int bad=0;
  for(int i=0;i<N;i++){ int32_t s=0; for(int j=0;j<N;j++) s+=(int32_t)A[i][j]*x[j]; int32_t want=-x[i]*s+Ai[i]; if(want!=dq[i]) bad++; }
  printf("bad dq %d\n",bad);
  return 0;
}
