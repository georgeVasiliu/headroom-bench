#include <stdio.h>
#include <time.h>
#include <immintrin.h>
#define N 178
#define W (2*N-1)
#define WP (((W+15)/16)*16)
static short A2[3*N+32]; static short KX[WP+16];
int main(){
  int i; for(i=0;i<3*N+32;i++) A2[i]=(short)(i%3)-1; for(i=0;i<WP+16;i++) KX[i]=(short)((i*7)%21-10);
  int tot=0; clock_t t0=clock();
  for(int rep=0;rep<10000;rep++){
    for(int j=0;j<N;j++){
      const short*w=A2+j+1;
      __m256i acc=_mm256_setzero_si256();
      for(int m=0;m<WP;m+=16){
        __m256i kv=_mm256_loadu_si256((const __m256i*)(KX+m));
        __m256i wv=_mm256_loadu_si256((const __m256i*)(w+m));
        acc=_mm256_add_epi32(acc,_mm256_madd_epi16(kv,wv));
      }
      __m128i lo=_mm256_castsi256_si128(acc),hi=_mm256_extracti128_si256(acc,1);
      __m128i s=_mm_add_epi32(lo,hi); s=_mm_hadd_epi32(s,s); s=_mm_hadd_epi32(s,s);
      tot+=_mm_cvtsi128_si32(s);
    }
  }
  double dt=(double)(clock()-t0)/CLOCKS_PER_SEC;
  printf("10000 full-neighborhood evals in %.3f s -> %.1f iters/s, tot=%d\n",dt,10000/dt,tot);
  return 0;
}
