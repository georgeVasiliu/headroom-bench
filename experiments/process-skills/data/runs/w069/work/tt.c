#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <immintrin.h>
#define N 178
static int pbuf[3*N+64]; static int *p=pbuf+N+32;
static int A32[1024],B32[1024],C32[1024],C[N];
static uint64_t rs=12345; static inline uint64_t xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static inline int deltaE(int j){
  const __m256i ajv=_mm256_set1_epi32(p[j]); __m256i acc=_mm256_setzero_si256();
  const int*u=A32+j,*w=B32+(N-1-j);
  for(int k=1;k<N;k+=8){
    __m256i uu=_mm256_loadu_si256((const __m256i*)(u+k));
    __m256i ww=_mm256_loadu_si256((const __m256i*)(w+k));
    __m256i cc=_mm256_loadu_si256((const __m256i*)(C32+k));
    __m256i v=_mm256_mullo_epi32(ajv,_mm256_add_epi32(uu,ww));
    __m256i t=_mm256_mullo_epi32(v,_mm256_sub_epi32(v,cc));
    acc=_mm256_add_epi32(acc,_mm256_slli_epi32(t,2));
  }
  __m128i s=_mm_add_epi32(_mm256_castsi256_si128(acc),_mm256_extracti128_si256(acc,1));
  s=_mm_hadd_epi32(s,s);s=_mm_hadd_epi32(s,s);return _mm_cvtsi128_si32(s);
}
int main(){
 memset(A32,0,sizeof(A32));memset(B32,0,sizeof(B32));memset(C32,0,sizeof(C32));
 for(int i=0;i<N;i++){p[i]=(xr()&1)?1:-1;A32[i]=p[i];B32[N-1-i]=p[i];}
 for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=p[i]*p[i+k];C[k]=c;C32[k]=c;}
 double t1=now(); long long cnt=0,acc=0;
 while(now()-t1<2.0){ for(int j=0;j<N;j++){acc+=deltaE(j);} cnt+=N; }
 double dt=now()-t1;
 printf("deltaE/s=%.0f  ns/call=%.2f  scans/s=%.0f (acc=%lld)\n",cnt/dt,1e9*dt/cnt,cnt/dt/N,acc);
 return 0;}
