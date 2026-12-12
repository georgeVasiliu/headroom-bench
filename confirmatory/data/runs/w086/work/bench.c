#include <stdio.h>
#include <stdlib.h>
#include <time.h>
static int N=178; static int a[300], C[300]; static int sv[300], qv[300]; static int tabu[300]; static long long E;
static double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+t.tv_nsec*1e-9;}
int main(){
  for(int i=1;i<=N;i++){a[i]=(i*7%3)?1:-1;tabu[i]=0;}
  for(int k=1;k<N;k++){C[k]=k%5-2;}
  E=12345;
  double t0=now();
  for(int rep=0;rep<200000;rep++){
    int j,k;
    for(j=1;j<=N;j++){sv[j]=0;qv[j]=0;}
    for(k=1;k<N;k++){
      int c=C[k]; const int*ak=a+k; int lim=N-k; const int*am=a-k;
      for(j=1;j<=lim;j++) sv[j]+=c*ak[j];
      for(j=k+1;j<=N;j++) sv[j]+=c*am[j];
      for(j=k+1;j<=lim;j++) qv[j]+=a[j+k]*a[j-k];
    }
    long long bd=1LL<<60; int bj=-1;
    for(j=1;j<=N;j++){
      long long d=-4LL*a[j]*sv[j]+4LL*(N-1)+8LL*qv[j];
      if(tabu[j]>rep && d>=0) continue;
      if(d<bd){bd=d;bj=j;}
    }
    if(bj<0)bj=1;
    { int ai=a[bj]; for(k=1;k<N;k++){int hi=(bj+k<=N)?a[bj+k]:0;int lo=(bj-k>=1)?a[bj-k]:0;int d=-2*ai*(hi+lo);E+=2LL*C[k]*d+(long long)d*d;C[k]+=d;} a[bj]=-ai; }
  }
  double t1=now();
  printf("per iter %.3f us  (%d iters in %.2fs)\n",(t1-t0)*1e6/200000,200000,t1-t0);
  return 0;
}
