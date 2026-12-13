#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#define N 650
static int ndiv[N+1]; static int divs[N+1][32];
static int Sd[N+1][N+1]; static int Md[N+1];
static int x[N+1];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
static inline double rndd(){return (xr()>>11)*(1.0/9007199254740992.0);}
static void setup(){memset(ndiv,0,sizeof(ndiv));for(int d=1;d<=N;d++){for(int p=d;p<=N;p+=d) if(ndiv[p]<32) divs[p][ndiv[p]++]=d;}}
static long long energy(){long long E=0;for(int d=1;d<=N;d++){int t=0;int m=0;for(int i=d;i<=N;i+=d){t+=x[i];Sd[d][m++]=t;E+=(long long)t*t;}Md[d]=m;}return E;}
static inline long long flipdelta(int p){int xp=x[p];long long tot=0;for(int q=0;q<ndiv[p];q++){int d=divs[p][q];int i0=p/d-1;int M=Md[d];int*arr=Sd[d];long long T=0;for(int m=i0;m<M;m++)T+=arr[m];tot+=-4LL*xp*T+4LL*(M-i0);}return tot;}
static inline void doflip(int p){int xp=x[p];x[p]=-xp;int delta=-2*xp;for(int q=0;q<ndiv[p];q++){int d=divs[p][q];int i0=p/d-1;int M=Md[d];int*arr=Sd[d];for(int m=i0;m<M;m++)arr[m]+=delta;}}
int main(int argc,char**argv){
  double T0=atof(argv[1]),T1=atof(argv[2]); long long iters=atoll(argv[3]); setup();
  rs^=12345;
  for(int i=1;i<=N;i++) x[i]=(xr()&1)?1:-1;
  long long E=energy(); long long best=E;
  clock_t st=clock();
  for(long long it=0;it<iters;it++){
    double T=T0*pow(T1/T0,(double)it/iters);
    int p=1+rnd(N); long long dE=flipdelta(p);
    if(dE<=0||rndd()<exp(-(double)dE/T)){doflip(p);E+=dE;if(E<best)best=E;}
  }
  printf("final %lld best %lld time %.2f\n",E,best,(double)(clock()-st)/CLOCKS_PER_SEC);
  return 0;
}
