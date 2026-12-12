#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int N;
static int *M; static int **S; static int *x;
static int (*divs)[32]; static int *ndiv;
static long long E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}
static void init_state(){
  M=calloc(N+1,sizeof(int)); S=calloc(N+1,sizeof(int*)); x=calloc(N+1,sizeof(int));
  divs=calloc(N+1,sizeof(*divs)); ndiv=calloc(N+1,sizeof(int));
  for(int d=1;d<=N;d++){M[d]=N/d;S[d]=malloc(sizeof(int)*(M[d]+1));}
  for(int d=1;d<=N;d++)for(int j=d;j<=N;j+=d)divs[j][ndiv[j]++]=d;
}
static void setx(int *xx){
  memcpy(x,xx,sizeof(int)*(N+1)); E=0;
  for(int d=1;d<=N;d++){int t=0;for(int m=1;m<=M[d];m++){t+=x[m*d];S[d][m]=t;E+=(long long)t*t;}}
}
static inline long long flipdelta(int j){
  long long dl=0; int xj=x[j];
  for(int q=0;q<ndiv[j];q++){int d=divs[j][q];int *s=S[d];int m0=j/d;
    for(int m=m0;m<=M[d];m++){int nv=s[m]-2*xj;dl+=(long long)nv*nv-(long long)s[m]*s[m];}}
  return dl;
}
static inline void doflip(int j){
  int xj=x[j];
  for(int q=0;q<ndiv[j];q++){int d=divs[j][q];int *s=S[d];int m0=j/d;
    for(int m=m0;m<=M[d];m++)s[m]-=2*xj;}
  x[j]=-xj;
}
static void quench(){
  int improved=1;
  while(improved){ improved=0;
    for(int j=2;j<=N;j++){ long long dl=flipdelta(j); if(dl<0){doflip(j);E+=dl;improved=1;} } }
}
int main(int argc,char**argv){
  N=atoi(argv[1]); long long iters=atoll(argv[2]); double T0=atof(argv[3]); double T1=atof(argv[4]);
  int restarts=atoi(argv[5]); if(argc>6)rs=strtoull(argv[6],0,10);
  init_state();
  long long bestE=1LL<<62;
  int *xx=malloc(sizeof(int)*(N+1));
  for(int r=0;r<restarts;r++){
    xx[1]=1; for(int i=2;i<=N;i++)xx[i]=(rnd()&1)?1:-1;
    setx(xx);
    for(long long it=0;it<iters;it++){
      double T=T0*pow(T1/T0,(double)it/(double)iters);
      int j=2+(int)(rnd()%(N-1));
      long long dl=flipdelta(j);
      if(dl<=0 || rndd()<exp(-(double)dl/T)){doflip(j);E+=dl;}
    }
    quench();
    if(E<bestE)bestE=E;
  }
  long long LB=0; for(int d=1;d<=N;d++)LB+=(M[d]+1)/2;
  printf("N=%d bestE=%lld LB=%lld ratio=%.3f diff=%lld\n",N,bestE,LB,(double)bestE/LB,bestE-LB);
  return 0;
}
