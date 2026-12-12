#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int A[N][N];
static int x[N];
static long long h[N];
static int L[N+1];

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}

static long long energy(){
  long long E=0;
  for(int d=1;d<=N;d++){long long t=0;for(int i=d-1;i<N;i+=d){t+=x[i];E+=t*t;}}
  return E;
}
static void build(){
  for(int d=1;d<=N;d++)L[d]=N/d;
  for(int i=1;i<=N;i++)for(int j=1;j<=N;j++){
    int a=i,b=j; while(b){int t=a%b;a=b;b=t;} int g=a;
    int s=0; int mx= i>j?i:j;
    for(int d=1;d<=g;d++) if(g%d==0) s+= L[d]-mx/d+1;
    A[i-1][j-1]=s;
  }
}
static void initfields(){
  for(int i=0;i<N;i++){long long s=0;for(int j=0;j<N;j++)s+=(long long)A[i][j]*x[j];h[i]=s;}
}
int main(int argc,char**argv){
  build();
  double T0=atof(argv[1]), T1=atof(argv[2]);
  long long iters=atoll(argv[3]);
  unsigned long long seed=strtoull(argv[4],0,10);
  rs^=seed*2654435761ULL+12345;
  int bestx[N]; long long bestE=1LL<<60;
  // init random
  for(int i=0;i<N;i++)x[i]=(rnd()&1)?1:-1;
  initfields();
  long long E=energy();
  double lr=log(T1/T0);
  for(long long it=0;it<iters;it++){
    double T=T0*exp(lr*(double)it/(double)iters);
    int i=rnd()%N;
    long long dE=-4LL*x[i]*h[i]+4LL*A[i][i];
    if(dE<=0 || rndd()<exp(-(double)dE/T)){
      x[i]=-x[i]; E+=dE;
      for(int j=0;j<N;j++) h[j]+=2LL*x[i]*A[j][i];
      if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));}
    }
  }
  // greedy descent from best
  memcpy(x,bestx,sizeof(x)); initfields(); E=energy();
  int improved=1;
  while(improved){improved=0;
    for(int i=0;i<N;i++){
      long long dE=-4LL*x[i]*h[i]+4LL*A[i][i];
      if(dE<0){x[i]=-x[i];E+=dE;for(int j=0;j<N;j++)h[j]+=2LL*x[i]*A[j][i];improved=1;}
    }
  }
  printf("%lld\n",E);
  FILE*f=fopen("best_sa.txt","a");
  for(int i=0;i<N;i++)fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  return 0;
}
