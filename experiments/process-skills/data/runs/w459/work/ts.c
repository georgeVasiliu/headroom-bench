#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
#define N 178
#define H (N/2)
static int Abuf[4*N+64];
static int *a=Abuf+N+16;
static long long C[N],E;
static uint64_t rs=777;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static void computeAll(void){ E=0; for(int k=1;k<N;k++){ long long c=0; for(int i=1;i+k<=N;i++) c+=(long long)a[i]*a[i+k]; C[k]=c; E+=c*c; } }
static int dkbuf[N];
static long long pairDelta(int j){
  int j2=N+1-j, aj=a[j], aj2=a[j2];
  int k0=j2-j; if(k0<0) k0=-k0;
  long long dE=0; const int*p1=a+j,*p2=a+j2;
  for(int k=1;k<N;k+=2){
    int dk=-2*(aj*(p1[k]+p1[-k])+aj2*(p2[k]+p2[-k]));
    if(k==k0) dk+=4*aj*aj2;
    dkbuf[k]=dk; dE+=2*C[k]*dk+(long long)dk*dk;
  }
  return dE;
}
static void pairApply(int j){ int j2=N+1-j; for(int k=1;k<N;k+=2) C[k]+=dkbuf[k]; a[j]=-a[j]; a[j2]=-a[j2]; }
int main(void){
  memset(Abuf,0,sizeof Abuf);
  for(int i=1;i<=H;i++){ int v=(xr()&1)?1:-1,i2=N+1-i; if(i&1){a[i]=v;a[i2]=-v;}else{a[i]=v;a[i2]=v;} }
  computeAll();
  printf("init E=%lld\n",E);
  for(int k=2;k<N;k+=2) if(C[k]) { printf("even C_%d=%lld NOT ZERO\n",k,C[k]); break; }
  for(int t=0;t<300;t++){
    int j=1+(int)(xr()%H);
    long long d=pairDelta(j);
    pairApply(j); E+=d;
    long long C2[N],E2=0; for(int k=1;k<N;k++){ long long c=0; for(int i=1;i+k<=N;i++) c+=(long long)a[i]*a[i+k]; C2[k]=c; E2+=c*c; }
    if(E2!=E){ printf("MISMATCH t=%d j=%d E=%lld E2=%lld d=%lld\n",t,j,E,E2,d);
      for(int k=1;k<N;k++) if(C2[k]!=C[k]){ printf(" k=%d C=%lld C2=%lld\n",k,C[k],C2[k]); if(k>2) break; } return 1; }
    for(int k=2;k<N;k+=2) if(C2[k]) { printf("even C_%d=%lld nonzero at t=%d\n",k,C2[k],t); return 1; }
  }
  printf("all ok\n"); return 0;
}
