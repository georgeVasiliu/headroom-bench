#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <limits.h>

#define N 650
#define MAXDIV 32

static int M[N+1];
static int ndiv[N+1];
static int dv[N+1][MAXDIV];
static int x[N+1];
static double G[N+1];
static double Akk[N+1];

static unsigned long long rngstate;
static inline unsigned long long xrand(void){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static inline double urand(void){ return (double)(xrand()>>11)*(1.0/9007199254740992.0);}

static long long energy(void){
  long long E=0;
  for(int d=1;d<=N;d++){ long long t=0; int m=M[d];
    for(int i=1;i<=m;i++){ t+=x[i*d]; E+=t*t; } }
  return E;
}

/* build G = A x  (A_jk = sum_{d|gcd(j,k)} (M_d - max(j/d,k/d)+1)) */
static void build(void){
  for(int k=1;k<=N;k++) G[k]=0.0;
  static int buf[N+2];
  for(int d=1;d<=N;d++){
    int m=M[d]; int t=0;
    for(int i=1;i<=m;i++){ t+=x[i*d]; buf[i]=t; }
    double run=0.0;
    for(int i=m;i>=1;i--){ run+=(double)buf[i]; G[i*d]+=run; }
  }
}

static inline double tryflip(int k){ return -4.0*x[k]*G[k] + 4.0*Akk[k]; }

static inline void doflip(int k){
  int xo=x[k]; x[k]=-xo;
  double c=-2.0*(double)xo;
  int *dl=dv[k]; int nd=ndiv[k];
  for(int a=0;a<nd;a++){
    int d=dl[a]; int i0=k/d; int m=M[d];
    double base=(double)(m-i0+1)*c;
    for(int j=d;j<=N;j+=d){
      int i=j/d;
      if(i<=i0) G[j]+=base; else G[j]+=(double)(m-i+1)*c;
    }
  }
}

static int sweep(int *order){
  int improved=0;
  for(int a=0;a<N;a++){
    int k=order[a];
    double dE=tryflip(k);
    if(dE<0.0){ doflip(k); improved=1; }
  }
  return improved;
}
static void descend(void){
  int order[N+1]; for(int i=1;i<=N;i++) order[i-1]=i;
  while(sweep(order)){}
}
static void descend_rand(void){
  int order[N+1]; for(int i=1;i<=N;i++) order[i-1]=i;
  for(;;){
    for(int i=N-1;i>0;i--){int j=(int)(urand()*(i+1)); int t=order[i];order[i]=order[j];order[j]=t;}
    if(!sweep(order)) break;
  }
}

static long long bestE;
static int bestx[N+1];
static const char *bestfile="best.txt";

static void savebest(long long E){
  if(E>=bestE) return;
  bestE=E;
  memcpy(bestx,x,sizeof(x));
  FILE *f=fopen(bestfile,"w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static void readbest(void){
  bestE=LLONG_MAX;
  FILE *f=fopen(bestfile,"r");
  if(!f) return;
  int i=1,c;
  while((c=fgetc(f))!=EOF){
    if(c=='+') x[i++]=1; else if(c=='-') x[i++]=-1;
    if(i>N) break;
  }
  fclose(f);
  if(i>N){ bestE=energy(); memcpy(bestx,x,sizeof(x)); }
}

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

int main(int argc,char**argv){
  /* divisor tables + Akk */
  for(int d=1;d<=N;d++){
    M[d]=N/d;
    for(int j=d;j<=N;j+=d){ if(ndiv[j]<MAXDIV) dv[j][ndiv[j]++]=d; Akk[j]+=(double)(M[d]-j/d+1); }
  }
  unsigned long long seed=argc>1?strtoull(argv[1],0,10):12345;
  double tlimit=argc>2?atof(argv[2]):10.0;
  double T0=argc>3?atof(argv[3]):300.0;
  double T1=argc>4?atof(argv[4]):0.5;
  rngstate=seed*2654435761ULL+88172645463325252ULL;
  if(!rngstate) rngstate=1;
  readbest();
  double tstart=now();
  long long globest=bestE;
  int restarts=0;
  while(now()-tstart<tlimit){
    restarts++;
    for(int i=1;i<=N;i++) x[i]= (urand()<0.5)?-1:1;
    build();
    long long E=energy();
    /* SA */
    double T=T0;
    long long iters=(long long)2000000;
    double cool=pow(T1/T0,1.0/(double)iters);
    for(long long it=0; it<iters; it++){
      int k=1+(int)(urand()*N);
      double dE=tryflip(k);
      if(dE<=0.0 || urand()<exp(-dE/T)) doflip(k);
      T*=cool;
    }
    descend_rand();
    E=energy();
    if(E<globest){ globest=E; }
    savebest(E);
  }
  fprintf(stderr,"restarts=%d bestE=%lld\n",restarts,bestE);
  printf("%lld\n",bestE);
  return 0;
}
