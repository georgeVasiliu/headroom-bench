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

static int tabu[N];
static long long delta[N];

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):20.0;
  if(argc>2) rngstate = strtoull(argv[2],0,10)*2654435761ULL+12345;
  int tenlo = argc>3?atoi(argv[3]):8;
  int tenhi = argc>4?atoi(argv[4]):18;
  int stall = argc>5?atoi(argv[5]):20000;
  int kick = argc>6?atoi(argv[6]):10;
  buildA();
  const char* initf = argc>7?argv[7]:0;
  if(initf){
    FILE*f=fopen(initf,"r"); int k=0,c;
    while((c=fgetc(f))!=EOF){ if(c=='+'||c=='-'){ if(k<N) x[k++]=(c=='+'?1:-1);} }
    fclose(f);
  } else { for(int i=0;i<N;i++) x[i]= (xr()&1)?1:-1; }
  recompute();
  bestE=Ecur; memcpy(bestx,x,sizeof(x)); savebest();
  fprintf(stderr,"init E=%lld\n",Ecur);
  double t0=now();
  long long iter=0, lastimp=0;
  for(int i=0;i<N;i++) tabu[i]=0;
  while(now()-t0<tlimit*0.6){
    // best move among non-tabu (with aspiration)
    long long bd = (1LL<<60); int bi=-1;
    for(int i=0;i<N;i++){
      long long d = -4LL*x[i]*g[i] + 4LL*Ad[i];
      if(tabu[i]<=iter || Ecur+d<bestE){ if(d<bd){bd=d;bi=i;} }
    }
    if(bi<0){ // all tabu: clear
      for(int i=0;i<N;i++) tabu[i]=0; continue;
    }
    flip(bi);
    tabu[bi] = (int)(iter + tenlo + (int)(xr()%(unsigned)(tenhi-tenlo+1)));
    iter++;
    if(Ecur<bestE){ bestE=Ecur; memcpy(bestx,x,sizeof(x)); savebest(); lastimp=iter; fprintf(stderr,"iter %lld best %lld\n",iter,bestE);}
    if(iter-lastimp>stall){
      // restart from best + kick
      memcpy(x,bestx,sizeof(x));
      int k=1+(int)(xr()%(unsigned)(kick*(1+(int)(xr()%4))));
      for(int t=0;t<k;t++){int i=rndN(); x[i]=(signed char)-x[i];}
      recompute();
      for(int i=0;i<N;i++) tabu[i]=0;
      lastimp=iter;
      if((xr()%8)==0){ for(int i=0;i<N;i++) x[i]=(xr()&1)?1:-1; recompute(); }
    }
    if((iter&1023)==0 && now()-t0>tlimit) break;
  }
  fprintf(stderr,"tabu end best %lld iters %lld\n",bestE,iter);
  // 2-opt descent phase
  memcpy(x,bestx,sizeof(x)); recompute(); Ecur=bestE;
  long long pairs=0;
  while(now()-t0<tlimit){
    int imp=1;
    while(imp){
      imp=0;
      for(int i=0;i<N;i++){
        long long d = -4LL*x[i]*g[i] + 4LL*Ad[i];
        if(d<0){ flip(i); imp=1; }
      }
      if(Ecur<bestE){ bestE=Ecur; memcpy(bestx,x,sizeof(x)); savebest(); fprintf(stderr,"desc best %lld\n",bestE);}
      if(now()-t0>=tlimit) break;
    }
    if(now()-t0>=tlimit) break;
    // find best improving pair
    long long bd=0; int bi=-1,bj=-1;
    for(int i=0;i<N;i++){
      long long di = -4LL*x[i]*g[i] + 4LL*Ad[i];
      for(int j=i+1;j<N;j++){
        long long dj = -4LL*x[j]*g[j] + 4LL*Ad[j];
        long long c = di+dj+8LL*A[i][j]*(long long)x[i]*x[j];
        if(c<bd){bd=c;bi=i;bj=j;}
      }
    }
    if(bi<0) break;
    flip(bi); flip(bj); pairs++;
    if(Ecur<bestE){ bestE=Ecur; memcpy(bestx,x,sizeof(x)); savebest(); fprintf(stderr,"pair best %lld npairs %lld\n",bestE,pairs);}
  }
  fprintf(stderr,"final best %lld iters %lld pairs %lld\n",bestE,iter,pairs);
  return 0;
}
