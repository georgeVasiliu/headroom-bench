#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <immintrin.h>
#define SZ 600
static int N=178; static int8_t a[256]; static int8_t ap[SZ],ra[SZ]; static int16_t C[SZ]; static long long E;
static void setup_pad(void){memset(ap,0,sizeof ap);memset(ra,0,sizeof ra);for(int t=0;t<N;t++){ap[t]=a[t];ra[t]=a[N-1-t];}C[0]=0;for(int k=N;k<SZ;k++)C[k]=0;}
static void recompute(void){memset(C,0,sizeof C);E=0;for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=(int)a[i]*a[i+k];C[k]=(int16_t)c;E+=(long long)c*c;}setup_pad();}
static inline long long evald(int i){
    const int8_t *P=ap+i+1; const int8_t *Q=ra+(N-1-i)+1;
    __m512i ai16=_mm512_set1_epi16(a[i]); __m512i acc=_mm512_setzero_si512(); __m512i ones=_mm512_set1_epi16(1);
    for(int b=0;b<192;b+=32){
        __m512i p=_mm512_cvtepi8_epi16(_mm256_loadu_si256((const __m256i*)(P+b)));
        __m512i q=_mm512_cvtepi8_epi16(_mm256_loadu_si256((const __m256i*)(Q+b)));
        __m512i u=_mm512_add_epi16(p,q); __m512i t=_mm512_mullo_epi16(u,ai16);
        __m512i t2=_mm512_mullo_epi16(t,t); __m512i cv=_mm512_loadu_si512((const void*)(C+1+b));
        __m512i tc=_mm512_mullo_epi16(t,cv); __m512i diff=_mm512_sub_epi16(t2,tc);
        acc=_mm512_add_epi32(acc,_mm512_madd_epi16(diff,ones));}
    long long s=0;int32_t tmp[16];_mm512_storeu_si512(tmp,acc);for(int j=0;j<16;j++)s+=tmp[j];return 4*s;}
static long long scal(int i){long long dE=0;for(int k=1;k<N;k++){int d=0;if(i+k<N)d+=a[i]*a[i+k];if(i-k>=0)d+=a[i-k]*a[i];d=-2*d;int nc=C[k]+d;dE+=(long long)nc*nc-(long long)C[k]*C[k];}return dE;}
static uint64_t rs=99; static inline uint64_t rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
int main(){for(int i=0;i<N;i++)a[i]=(rnd()&1)?1:-1;recompute();
 for(int t=0;t<200000;t++){int i=rnd()%N; long long s1=scal(i),s2=evald(i); if(s1!=s2){printf("BAD i=%d scal=%lld simd=%lld\n",i,s1,s2);return 1;}
   /* apply flip using doflip-like */
   int ai=a[i];for(int k=1;k<N;k++){int s=0;if(i+k<N)s+=a[i+k];if(i-k>=0)s+=a[i-k];C[k]=(int16_t)(C[k]-2*ai*s);}a[i]=-ai;ap[i]=a[i];ra[N-1-i]=a[i];}
 printf("OK\n");return 0;}
