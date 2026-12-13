#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <immintrin.h>
#define N 178
#define OFF 256
#define ASZ 1024
#define KMAX 192
static short Az[ASZ]; static short Rz[ASZ]; static short Cz[ASZ]; static int a[N+2];
static inline int hsum32(__m256i v){
    __m128i lo=_mm256_castsi256_si128(v), hi=_mm256_extracti128_si256(v,1);
    __m128i s=_mm_add_epi32(lo,hi); s=_mm_hadd_epi32(s,s); s=_mm_hadd_epi32(s,s);
    return _mm_cvtsi128_si32(s);
}
static inline long long delta_p(int p){
    const short*fw=Az+OFF+p;
    const short*bw=Rz+OFF-p;
    __m256i a1=_mm256_setzero_si256(), a2=_mm256_setzero_si256();
    for(int k=1;k<=KMAX;k+=16){
        __m256i s1=_mm256_loadu_si256((const __m256i*)(fw+k));
        __m256i s2=_mm256_loadu_si256((const __m256i*)(bw+k));
        __m256i s=_mm256_add_epi16(s1,s2);
        __m256i c=_mm256_loadu_si256((const __m256i*)(Cz+k));
        a1=_mm256_add_epi32(a1,_mm256_madd_epi16(s,c));
        a2=_mm256_add_epi32(a2,_mm256_madd_epi16(s,s));
    }
    return -4LL*a[p]*hsum32(a1)+4LL*hsum32(a2);
}
static long long fullE(void){long long e=0;for(int k=1;k<N;k++){int c=0;for(int i=1;i+k<=N;i++)c+=a[i]*a[i+k];e+=(long long)c*c;}return e;}
static void loadall(void){
    memset(Az,0,sizeof(Az)); memset(Rz,0,sizeof(Rz)); memset(Cz,0,sizeof(Cz));
    for(int i=1;i<=N;i++){Az[OFF+i]=a[i];Rz[OFF-i]=a[i];}
    for(int k=1;k<N;k++){int c=0;for(int i=1;i+k<=N;i++)c+=a[i]*a[i+k];Cz[k]=c;}
}
int main(){
    srand(7);
    for(int i=1;i<=N;i++)a[i]=(rand()&1)?1:-1;
    loadall();
    long long E0=fullE();
    for(int p=1;p<=N;p++){
        long long d=delta_p(p);
        a[p]=-a[p]; long long E1=fullE(); a[p]=-a[p];
        if(E1-E0!=d){printf("MISMATCH p=%d d=%lld actual=%lld\n",p,d,E1-E0);return 1;}
    }
    printf("delta OK, E0=%lld\n",E0);
    return 0;
}
