#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int n_d[N+2], off[N+2];
static int *S; static int x[N+2];
static int ndiv[N+2], divs[N+2][40];
static long long E;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(){return (rnd()>>11)*(1.0/9007199254740992.0);}

static void build(){
  for(int d=1;d<=N;d++) n_d[d]=N/d;
  off[1]=0;
  for(int d=1;d<=N;d++) off[d+1]=off[d]+n_d[d]+1;
  S=malloc(sizeof(int)*(off[N+1]+2));
  for(int i=1;i<=N;i++){ndiv[i]=0;}
  for(int d=1;d<=N;d++) for(int k=d;k<=N;k+=d) divs[k][ndiv[k]++]=d;
}
static void setx(){
  for(int d=1;d<=N;d++){int *s=S+off[d];int t=0;for(int m=1;m<=n_d[d];m++){t+=x[d*m];s[m]=t;}}
  E=0;
  for(int d=1;d<=N;d++){int *s=S+off[d];for(int m=1;m<=n_d[d];m++) E+=(long long)s[m]*s[m];}
}
static long long fullE(){
  long long e=0;
  for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];e+=(long long)t*t;}}
  return e;
}
// returns delta; if apply, updates S and x
static long long flip(int k,int apply){
  int xk=x[k]; long long delta=0;
  int *dv=divs[k], nd=ndiv[k];
  for(int q=0;q<nd;q++){
    int d=dv[q]; int j=k/d; int nm=n_d[d]; int *s=S+off[d];
    long long dl=0;
    for(int m=j;m<=nm;m++) dl += -4LL*xk*s[m]+4;
    delta+=dl;
    if(apply){for(int m=j;m<=nm;m++) s[m]-=2*xk;}
  }
  if(apply){x[k]=-xk;E+=delta;}
  return delta;
}
static void writebest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
int main(int argc,char**argv){
  unsigned long long seed = argc>1?strtoull(argv[1],0,10):12345;
  long long iters = argc>2?atoll(argv[2]):2000000;
  double T0 = argc>3?atof(argv[3]):80.0;
  double T1 = argc>4?atof(argv[4]):0.05;
  rs = seed*2654435761ULL+88172645463325252ULL; if(!rs)rs=1;
  build();
  // init random
  for(int i=1;i<=N;i++) x[i]= (rnd()>>33)&1? 1:-1;
  setx();
  long long best=E;
  static int bestx[N+2]; memcpy(bestx,x,sizeof(x));
  int order[N+2];
  // greedy descent first
  for(int pass=0;pass<200;pass++){
    for(int i=1;i<=N;i++) order[i]=i;
    for(int i=N;i>1;i--){int j=1+(int)(rnd()%(unsigned)i); int t=order[i];order[i]=order[j];order[j]=t;}
    int improved=0;
    for(int oi=1;oi<=N;oi++){int k=order[oi]; if(flip(k,0)<0){flip(k,1);improved=1;}}
    if(!improved) break;
  }
  if(E<best){best=E;memcpy(bestx,x,sizeof(x));}
  double T=T0;
  double cool=pow(T1/T0, 1.0/(double)iters);
  for(long long it=0; it<iters; it++){
    int k=1+(int)(rnd()%(unsigned)N);
    long long dl=flip(k,0);
    if(dl<=0) flip(k,1);
    else if(rndd()<exp(-(double)dl/T)) flip(k,1);
    if(E<best){best=E;memcpy(bestx,x,sizeof(x));}
    T*=cool;
    if(T<T1)T=T1;
    if((it&((1<<20)-1))==0){ /* reheat-ish: greedy polish occasionally */ }
  }
  // final greedy
  memcpy(x,bestx,sizeof(x)); setx();
  for(int pass=0;pass<500;pass++){
    for(int i=1;i<=N;i++) order[i]=i;
    for(int i=N;i>1;i--){int j=1+(int)(rnd()%(unsigned)i); int t=order[i];order[i]=order[j];order[j]=t;}
    int improved=0;
    for(int oi=1;oi<=N;oi++){int k=order[oi]; if(flip(k,0)<0){flip(k,1);improved=1;}}
    if(!improved) break;
  }
  if(E<best){best=E;memcpy(bestx,x,sizeof(x));}
  printf("seed %llu iters %lld best %lld fullE %lld\n",seed,iters,best,({memcpy(x,bestx,sizeof(x));setx();fullE();}));
  char path[256]; snprintf(path,256,"/work/c/best_%llu.txt",seed);
  memcpy(x,bestx,sizeof(x)); writebest(path);
  return 0;
}
