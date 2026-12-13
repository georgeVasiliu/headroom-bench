#include <stdio.h>
#include <stdint.h>
#include <string.h>
#include <stdlib.h>
#include <math.h>
#define N 178
static int Abuf[4*N+64];
static int *a=Abuf+N+16;
static long long C[N],E;
static uint64_t rs=999;
static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static void computeAll(void){ E=0; for(int k=1;k<N;k++){ long long c=0; for(int i=1;i+k<=N;i++) c+=(long long)a[i]*a[i+k]; C[k]=c; E+=c*c; } }
static long long deltaFlip(int j){ long long d=0; int aj=a[j]; const int*p=a+j;
 for(int k=1;k<N;k++){ int s=p[k]+p[-k]; d+=(long long)s*(s-aj*C[k]); } return 4*d; }
static void applyFlip(int j){ int aj=a[j]; const int*p=a+j; for(int k=1;k<N;k++) C[k]-=2*aj*(p[k]+p[-k]); a[j]=-aj; }
int main(int argc,char**argv){
  int trials=atoi(argv[1]);
  double sumE=0; int best=1<<30;
  for(int t=0;t<trials;t++){
    memset(Abuf,0,sizeof Abuf);
    for(int i=1;i<=N;i++) a[i]=(xr()&1)?1:-1;
    computeAll();
    long long d[N+1];
    int steps=0;
    for(;;){
      long long mn=1LL<<60; int mj=0;
      for(int j=1;j<=N;j++){ d[j]=deltaFlip(j); if(d[j]<mn){mn=d[j];mj=j;} }
      if(mn>=0) break;
      applyFlip(mj); E+=mn; steps++;
    }
    double sumabs=0; long long mx=0;
    for(int j=1;j<=N;j++){ long long x=llabs(d[j]); sumabs+=x; if(x>mx)mx=x; }
    if(E<best) best=E;
    sumE+=E;
    if(t<5) printf("trial %d: localmin E=%lld steps=%d avg|dE|=%.1f max|dE|=%lld\n",t,E,steps,sumabs/N,mx);
  }
  printf("avg local min E=%.1f best=%d  F(avg)=%.3f\n",sumE/trials,best,(double)(N*N)/(2.0*(sumE/trials)));
  return 0;
}
