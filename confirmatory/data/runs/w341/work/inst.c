#define N 178
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <immintrin.h>
#define W (2*N-1)
#define WP (((W+15)/16)*16)
static short A2[3*N+32]; static short C[N]; static short AD[2*N]; static short KX[WP+16];
static long long E;
static inline int gv(int i){ return (i>=0&&i<N)?A2[N+i]:0; }
static void cd(int*dE){int j,m;KX[N-1]=0;for(m=0;m<N-1;m++){KX[m]=C[N-1-m];KX[2*N-2-m]=C[N-1-m];}for(m=W;m<WP;m++)KX[m]=0;
 for(j=0;j<N;j++){const short*w=A2+j+1;__m256i acc=_mm256_setzero_si256();
  for(m=0;m<WP;m+=16){acc=_mm256_add_epi32(acc,_mm256_madd_epi16(_mm256_loadu_si256((const __m256i*)(KX+m)),_mm256_loadu_si256((const __m256i*)(w+m))));}
  __m128i lo=_mm256_castsi256_si128(acc),hi=_mm256_extracti128_si256(acc,1);__m128i s=_mm_add_epi32(lo,hi);s=_mm_hadd_epi32(s,s);s=_mm_hadd_epi32(s,s);
  int sv=_mm_cvtsi128_si32(s);int G=N-2+AD[2*j];int aj=A2[N+j];dE[j]=-4*aj*sv+4*G;}}
static void af(int p){int k,t,ap=A2[N+p];for(k=1;k<N;k++)C[k]-=2*ap*(short)(gv(p+k)+gv(p-k));
 for(t=p;t<=p+N-1&&t<=2*N-2;t++){if(t==2*p)continue;AD[t]-=(short)(4*ap*gv(t-p));}A2[N+p]=-ap;}
int main(){
  srand(1);int i,k,t,u;
  for(i=0;i<N;i++)A2[N+i]=(rand()&1)?1:-1;
  for(k=1;k<N;k++){int c=0;for(i=0;i+k<N;i++)c+=A2[N+i]*A2[N+i+k];C[k]=c;}
  for(t=0;t<=2*N-2;t++){int s=0;for(u=0;u<N;u++){int v=t-u;if(v>=0&&v<N)s+=A2[N+u]*A2[N+v];}AD[t]=s;}
  int dE[N]; long long it=0; clock_t t0=clock();
  while((double)(clock()-t0)/CLOCKS_PER_SEC<2.0){cd(dE);int bj=0;for(i=1;i<N;i++)if(dE[i]<dE[bj])bj=i;af(bj);E+=dE[bj];it++;}
  printf("iters=%lld in 2s -> %.0f/s\n",it,it/2.0);return 0;}
