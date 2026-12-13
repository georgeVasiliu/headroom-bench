#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int M[N+1]; static int *S[N+1]; static int x[N+1];
static int divs[N+1][32]; static int ndiv[N+1];
static long long E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}
static void init_state(){
  for(int d=1;d<=N;d++){M[d]=N/d;S[d]=malloc(sizeof(int)*(M[d]+1));}
  for(int j=1;j<=N;j++)ndiv[j]=0;
  for(int d=1;d<=N;d++)for(int j=d;j<=N;j+=d)divs[j][ndiv[j]++]=d;
}
static void setx(int *xx){
  memcpy(x,xx,sizeof(int)*(N+1));
  E=0;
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
    for(int m=m0;m<=M[d];m++){int nv=s[m]-2*xj;s[m]=nv;}}
  x[j]=-xj;
}
static long long computeE(){
  long long e=0;
  for(int d=1;d<=N;d++)for(int m=1;m<=M[d];m++)e+=(long long)S[d][m]*S[d][m];
  return e;
}
static int bestx[N+1]; static long long bestE;
static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f);
  fputc('\n',f);fclose(f);
}
int main(int argc,char**argv){
  init_state();
  long long iters=atol(argv[1]); double T0=atof(argv[2]); double T1=atof(argv[3]);
  int restarts=atoi(argv[4]); const char*out=argv[5];
  if(argc>6)rs=strtoull(argv[6],0,10);
  bestE=1LL<<62;
  for(int r=0;r<restarts;r++){
    int xx[N+1]; xx[1]=1;
    for(int i=2;i<=N;i++)xx[i]=(rnd()&1)?1:-1;
    setx(xx);
    for(long long it=0;it<iters;it++){
      double frac=(double)it/(double)iters;
      double T=T0*pow(T1/T0,frac);
      int j=2+(int)(rnd()%(N-1));
      long long dl=flipdelta(j);
      if(dl<=0 || rndd()<exp(-(double)dl/T)){doflip(j);E+=dl;}
      if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(int)*(N+1));save(out);}
    }
    fprintf(stderr,"restart %d done, E=%lld best=%lld\n",r,bestE);
  }
  return 0;
}
