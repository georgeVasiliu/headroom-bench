#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int np, pr[200];
static int spf[N+1];
static int sgn[200];      /* sign for each prime */
static int x[N+1];
static int w[N+1];
static long long E;
static unsigned long long rs=12345678901234567ULL;
static inline unsigned long long rnd64(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndint(int n){return (int)(rnd64()%(unsigned long long)n);}
static inline double rnd01(){return (rnd64()>>11)*(1.0/9007199254740992.0);}
static double now(){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}

static void buildx(){
  x[1]=1;
  for(int n=2;n<=N;n++){int p=spf[n];int m=n/p;x[n]=x[m]*sgn[0];}
  /* fix: use prime index */
}
static int pidx[N+1];
static void buildx2(){
  x[1]=1;
  for(int n=2;n<=N;n++){int p=spf[n];x[n]=x[n/p]*sgn[pidx[p]];}
}
static long long evalE(){
  buildx2();
  long long e=0;int t=0;
  for(int m=1;m<=N;m++){t+=x[m];e+=(long long)w[m]*t*t;}
  return e;
}
int main(int argc,char**argv){
  double budget=atof(argv[1]);
  for(int i=2;i<=N;i++)spf[i]=(i%2==0)?2:0;
  for(int i=3;i*i<=N;i++) if(!spf[i]) for(int j=i*i;j<=N;j+=i) if(!spf[j])spf[j]=i;
  np=0;
  for(int i=2;i<=N;i++) if(!spf[i]){spf[i]=i;pr[np]=i;pidx[i]=np;np++;}
  for(int m=1;m<=N;m++)w[m]=N/m;
  for(int i=0;i<np;i++)sgn[i]= (rnd64()&1)?1:-1;
  E=evalE();
  printf("primes %d start E=%lld\n",np,E);
  long long best=E; int bsgn[200]; memcpy(bsgn,sgn,sizeof(sgn)); int bx[N+1];
  double T=8.0; double t0=now(); long long it=0;
  while(now()-t0<budget){
    int k=rndint(np);
    sgn[k]=-sgn[k];
    long long ne=evalE();
    long long de=ne-E;
    if(de<=0||rnd01()<exp(-(double)de/T)){
      E=ne;
      if(E<best){best=E;memcpy(bsgn,sgn,sizeof(sgn));buildx2();memcpy(bx,x,sizeof(x));printf("t=%.1f it=%lld E=%lld\n",now()-t0,it,best);fflush(stdout);}
    } else sgn[k]=-sgn[k];
    it++;
    T*=0.9999993;
    if(T<0.3){memcpy(sgn,bsgn,sizeof(sgn));E=evalE();T=6.0;}
  }
  /* output best */
  memcpy(sgn,bsgn,sizeof(sgn));buildx2();
  FILE*f=fopen(argv[2],"w");
  for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f);
  fputc('\n',f);fclose(f);
  printf("BEST %lld\n",best);
  return 0;
}
