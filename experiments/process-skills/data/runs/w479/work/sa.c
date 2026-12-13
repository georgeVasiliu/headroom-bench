#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static long long A[N][N];
static long long At[N][N];
static long long Ad[N];
static signed char x[N];
static long long g[N];
static long long Ecur;
static unsigned long long rngstate = 88172645463325252ULL;

static inline unsigned long long xr(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate;}
static inline int rndN(){ return (int)(xr()%(unsigned long long)N);}
static inline double urand(){ return (xr()>>11)*(1.0/9007199254740992.0); }

static void buildA(){
  memset(A,0,sizeof(A));
  for(int d=1; d<=N; d++){
    int n=N/d;
    for(int i=1;i<=n;i++) for(int j=1;j<=n;j++)
      A[i*d-1][j*d-1] += (long long)(n - (i>j?i:j) + 1);
  }
  for(int i=0;i<N;i++){Ad[i]=A[i][i]; for(int j=0;j<N;j++) At[i][j]=A[j][i];}
}

static void recompute(){
  for(int i=0;i<N;i++){ long long s=0; for(int j=0;j<N;j++) s+=A[i][j]*(long long)x[j]; g[i]=s;}
  Ecur=0; for(int i=0;i<N;i++) Ecur += (long long)x[i]*g[i];
}

static inline void flip(int i){
  Ecur += -4LL*x[i]*g[i] + 4LL*Ad[i];
  x[i] = (signed char)(-x[i]);
  long long c = 2LL*x[i];
  const long long *row = At[i];
  for(int j=0;j<N;j++) g[j] += c*row[j];
}

static long long bestE;
static signed char bestx[N];

static void savebest(){
  FILE *f=fopen("best.txt","w");
  for(int i=0;i<N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  f=fopen("bestE.txt","w"); fprintf(f,"%lld\n",bestE); fclose(f);
}

static double now(){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):20.0;
  if(argc>2) rngstate = strtoull(argv[2],0,10)*2654435761ULL+12345;
  buildA();
  const char* initf = argc>3?argv[3]:0;
  if(initf){
    FILE*f=fopen(initf,"r"); int k=0; int c;
    while((c=fgetc(f))!=EOF){ if(c=='+'||c=='-'){ if(k<N) x[k++]= (c=='+'?1:-1);} }
    fclose(f);
  } else { for(int i=0;i<N;i++) x[i]= (xr()&1)?1:-1; }
  recompute();
  bestE=Ecur; memcpy(bestx,x,sizeof(x)); savebest();
  fprintf(stderr,"init E=%lld\n",Ecur);
  double t0=now();
  long long steps=0;
  double T0=argc>4?atof(argv[4]):400.0, T1=argc>5?atof(argv[5]):0.05;
  int runlen = argc>6?atoi(argv[6]):400000;
  int kick = argc>7?atoi(argv[7]):8;
  int resetmode = argc>8?atoi(argv[8]):1;
  int run=0;
  while(now()-t0 < tlimit){
    // reset to best or random
    if(run==0 || resetmode==0 || (xr()%4)==0){ for(int i=0;i<N;i++) x[i]= (xr()&1)?1:-1; }
    else { memcpy(x,bestx,sizeof(x)); int k=1+(int)(xr()%(unsigned)kick); for(int t=0;t<k;t++){int i=rndN(); x[i]=(signed char)-x[i];} }
    recompute();
    double T=T0;
    double cool=pow(T1/T0, 1.0/runlen);
    for(int s=0;s<runlen;s++){
      int i=rndN();
      long long delta = -4LL*x[i]*g[i] + 4LL*Ad[i];
      if(delta<=0 || urand() < exp(-(double)delta/T)) flip(i);
      T*=cool;
      if((s&65535)==0 && now()-t0>tlimit) break;
    }
    // descent
    int improved=1;
    while(improved){
      improved=0;
      for(int t=0;t<N;t++){
        int i=rndN();
        long long delta = -4LL*x[i]*g[i] + 4LL*Ad[i];
        if(delta<0){ flip(i); improved=1; }
      }
      if(now()-t0>tlimit) break;
    }
    if(Ecur<bestE){ bestE=Ecur; memcpy(bestx,x,sizeof(x)); savebest(); fprintf(stderr,"run %d best %lld\n",run,bestE); }
    run++;
  }
  fprintf(stderr,"final best %lld runs %d\n",bestE,run);
  return 0;
}
