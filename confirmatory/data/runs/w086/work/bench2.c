#include <stdio.h>
#include <stdlib.h>
#include <time.h>
static int N=178; static int a[300], C[300]; static int sv[300], qv[300]; static int tabu[300]; static long long E;
static double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+t.tv_nsec*1e-9;}
int main(){
  for(int i=1;i<=N;i++){a[i]=(i*7%3)?1:-1;tabu[i]=0;}
  for(int k=1;k<N;k++){C[k]=k%5-2;}
  E=12345; int bj=5;
  int R=200000;
  double t0=now();
  for(int rep=0;rep<R;rep++){
    int j,k;
    for(j=1;j<=N;j++){sv[j]=0;qv[j]=0;}
    for(k=1;k<N;k++){
      int c=C[k]; const int*ak=a+k; int lim=N-k; const int*am=a-k;
      for(j=1;j<=lim;j++) sv[j]+=c*ak[j];
      for(j=k+1;j<=N;j++) sv[j]+=c*am[j];
    }
  }
  double t1=now();
  for(int rep=0;rep<R;rep++){
    int j,k;
    for(k=1;k<N;k++){
      int lim=N-k;
      for(j=k+1;j<=lim;j++) qv[j]+=a[j+k]*a[j-k];
    }
  }
  double t2=now();
  for(int rep=0;rep<R;rep++){
    int j; long long bd=1LL<<60;
    for(j=1;j<=N;j++){
      long long d=-4LL*a[j]*sv[j]+4LL*(N-1)+8LL*qv[j];
      if(tabu[j]>rep && d>=0) continue;
      if(d<bd){bd=d;bj=j;}
    }
    a[1]=-a[1];
  }
  double t3=now();
  for(int rep=0;rep<R;rep++){
    int k; int ai=a[bj];
    for(k=1;k<N;k++){int hi=(bj+k<=N)?a[bj+k]:0;int lo=(bj-k>=1)?a[bj-k]:0;int d=-2*ai*(hi+lo);E+=2LL*C[k]*d+(long long)d*d;C[k]+=d;}
    a[bj]=-ai;
  }
  double t4=now();
  printf("sv %.3f qv %.3f sel %.3f flip %.3f us\n",(t1-t0)*1e6/R,(t2-t1)*1e6/R,(t3-t2)*1e6/R,(t4-t3)*1e6/R);
  return 0;
}
