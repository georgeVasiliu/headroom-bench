#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
#define W (N+1)
static int C[W*W];
static int x[W];
static long long h[W], d[W];
static long long E,Ei;
static void buildC(){
  memset(C,0,sizeof C);
  for(int dd=1;dd<=N;dd++){int K=N/dd;
    for(int a=1;a<=K;a++){C[a*dd*W+a*dd]+=K-a+1;
      for(int b=a+1;b<=K;b++){int v=K-b+1;C[a*dd*W+b*dd]+=v;C[b*dd*W+a*dd]+=v;}}}
  Ei=0;for(int i=1;i<=N;i++)Ei+=C[i*W+i];
}
static void computeAll(){
  for(int i=1;i<=N;i++){long long s=0;int*o=C+i*W;for(int j=1;j<=N;j++)if(j!=i)s+=(long long)o[j]*x[j];h[i]=s;d[i]=-4LL*x[i]*s;}
  long long f=0;for(int i=1;i<=N;i++){int*o=C+i*W;for(int j=i+1;j<=N;j++)f+=(long long)o[j]*x[i]*x[j];}
  E=Ei+2*f;
}
static long long directE(){long long e=0,t;for(int dd=1;dd<=N;dd++){t=0;for(int i=dd;i<=N;i+=dd){t+=x[i];e+=t*t;}}return e;}
static void flip(int i){
  int xi=x[i]; long long dd=d[i]; E+=dd; x[i]=-xi;
  int*o=C+i*W; long long c=-2LL*xi;
  for(int j=1;j<=N;j++){ h[j]+=c*(long long)o[j]; d[j]=-4LL*x[j]*h[j]; }
  d[i]=-dd;
}
int main(){
  buildC();
  for(int i=1;i<=N;i++)x[i]=(i&1)?1:-1;
  computeAll();
  printf("init %lld %lld\n",E,directE());
  for(int t=0;t<200;t++){
    flip(1+(rand()%N)); flip(1+(rand()%N));
    if(directE()!=E){printf("flip broke at %d: %lld vs %lld\n",t,E,directE());return 1;}
  }
  printf("flips ok\n");
  // now check descend1
  for(;;){long long bv=0;int bi=-1;for(int i=1;i<=N;i++)if(d[i]<bv){bv=d[i];bi=i;} if(bi<0)break; flip(bi);
    if(directE()!=E){printf("desc1 broke\n");return 1;}}
  printf("desc1 ok %lld\n",E);
  // pair
  for(int t=0;t<5;t++){
    long long bv=0;int bi=-1,bj=-1;
    for(int i=1;i<=N;i++){int*o=C+i*W;long long di=d[i];long long s=8LL*x[i];
      for(int j=i+1;j<=N;j++){long long v=di+d[j]+s*(long long)o[j]*x[j]; if(v<bv){bv=v;bi=i;bj=j;}}}
    printf("pair best %lld (%d,%d)\n",bv,bi,bj);
    if(bi<0)break;
    flip(bi);flip(bj);
    printf("  after %lld vs %lld\n",E,directE());
  }
  return 0;
}
