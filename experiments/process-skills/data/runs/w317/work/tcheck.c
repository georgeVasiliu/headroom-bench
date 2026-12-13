#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <emmintrin.h>
#define N 178
#define N1 (N-1)
#define PADN 400
static int n=N;
static int a[N]; static int c[N]; static long long E;
static int16_t af[PADN], rvp[PADN], cv[256];
static void rebuild_aux(void){
    for(int i=0;i<PADN;i++){af[i]=0;rvp[i]=0;}
    for(int i=0;i<n;i++){af[i]=(int16_t)a[i];rvp[n-1-i]=(int16_t)a[i];}
    for(int k=1;k<n;k++) cv[k-1]=(int16_t)c[k];
    for(int k=n-1;k<256;k++) cv[k]=0;
}
static void recompute(void){E=0;for(int k=1;k<n;k++){int s=0;for(int i=0;i+k<n;i++)s+=a[i]*a[i+k];c[k]=s;E+=(long long)s*s;}rebuild_aux();}
static inline int hsum(__m128i v){int32_t t[4];_mm_storeu_si128((__m128i*)t,v);return t[0]+t[1]+t[2]+t[3];}
static inline long long delta_of(int j){
    const int16_t*p1=af+j+1; const int16_t*p2=rvp+(n-j);
    __m128i s1a=_mm_setzero_si128(),s1b=_mm_setzero_si128(),sc=_mm_setzero_si128();
    for(int k=0;k<N1;k+=8){
        __m128i cc=_mm_loadu_si128((const __m128i*)(cv+k));
        __m128i x=_mm_loadu_si128((const __m128i*)(p1+k));
        __m128i y=_mm_loadu_si128((const __m128i*)(p2+k));
        s1a=_mm_add_epi32(s1a,_mm_madd_epi16(cc,x));
        s1b=_mm_add_epi32(s1b,_mm_madd_epi16(cc,y));
        sc=_mm_add_epi32(sc,_mm_madd_epi16(x,y));
    }
    int s1=hsum(s1a)+hsum(s1b); int corr=hsum(sc);
    return -4LL*a[j]*s1+4LL*N1+8LL*corr;
}
static long long delta_brute(int j){
    long long s=0;
    for(int k=1;k<n;k++){int x=0;if(j+k<n)x+=a[j+k];if(j-k>=0)x+=a[j-k];int d=-2*a[j]*x;s+=2LL*c[k]*d+(long long)d*d;}
    return s;
}
int main(){
    srand(7); int bad=0;
    for(int trial=0;trial<200;trial++){
        for(int i=0;i<n;i++)a[i]=(rand()&1)?1:-1;
        recompute();
        for(int j=0;j<n;j++){ long long d1=delta_of(j),d2=delta_brute(j); if(d1!=d2){bad++;printf("MISMATCH j=%d %lld %lld\n",j,d1,d2);} }
        /* also check apply_flip changes E by delta */
        int j=rand()%n; long long d=delta_of(j); long long E0=E;
        int aj=a[j];
        for(int k=1;k<n;k++){int x=0;if(j+k<n)x+=a[j+k];if(j-k>=0)x+=a[j-k];c[k]+=-2*aj*x;}
        a[j]=-a[j]; long long E1=0; for(int k=1;k<n;k++)E1+=(long long)c[k]*c[k];
        if(E1-E0!=d){bad++;printf("APPLY MISMATCH %lld %lld\n",E1-E0,d);}
        recompute();
    }
    printf("bad=%d\n",bad);
    return 0;
}
