#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#define N 178
static int a[N],C[N]; static long long E;
static uint64_t rs=12345;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static void initC(void){ E=0; for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;} }
static inline void flip(int i){ int ai=a[i]; for(int k=1;k<N-i;k++) C[k]-=2*ai*a[i+k]; for(int k=1;k<=i;k++) C[k]-=2*a[i-k]*ai; a[i]=-ai; }
static inline int deltaof(int i){ int ai=a[i],s=0; for(int k=1;k<N-i;k++) s+=C[k]*a[i+k]; for(int k=1;k<=i;k++) s+=C[k]*a[i-k]; int m = (i<N-1-i)?i:(N-1-i); return 4*(N-1+3*m)-4*ai*s; }
int main(){ for(int i=0;i<N;i++) a[i]=(xr()&1)?1:-1; initC();
 for(int t=0;t<100000;t++){ int i=xr()%N; int d=deltaof(i); flip(i); E+=d;
   if(t%997==0){ long long EE=0; for(int k=1;k<N;k++){int c=0;for(int j=0;j+k<N;j++)c+=a[j]*a[j+k]; EE+=(long long)c*c; if(c!=C[k]){printf("C mismatch k=%d %d %d\n",k,c,C[k]);return 1;}}
     if(EE!=E){printf("E mismatch %lld %lld at t=%d\n",EE,E,t);return 1;} } }
 printf("ok E=%lld\n",E); return 0; }
