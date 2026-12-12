#include <stdio.h>
#include <stdint.h>
#include <string.h>
#define N 178
static int Abuf[4*N+64];
static int *a=Abuf+N+16;
static long long C[N],E;
static uint64_t rs=12345;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static void computeAll(void){ E=0; for(int k=1;k<N;k++){ long long c=0; for(int i=1;i+k<=N;i++) c+=(long long)a[i]*a[i+k]; C[k]=c; E+=c*c; } }
int main(void){
  memset(Abuf,0,sizeof Abuf);
  for(int i=1;i<=N;i++) a[i]=(xr()&1)?1:-1;
  computeAll();
  int j=165;
  printf("a164=%d a165=%d a166=%d C1=%lld\n",a[164],a[165],a[166],C[1]);
  printf("expect delta C1 = %d\n", -2*a[165]*(a[164]+a[166]));
  return 0;
}
