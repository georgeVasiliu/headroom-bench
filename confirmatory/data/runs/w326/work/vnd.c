#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650

static int x[N+1];
static long long A[N+1][N+1];
static long long Ax[N+1];
static int bestx[N+1];
static long long bestE, curE;
static unsigned long long rngstate=88172645463325252ULL;
static inline unsigned long long xr(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline double urand(){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }

static long long bruteE(){
  long long E=0;
  for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){ t+=x[i]; E+=t*t; } }
  return E;
}
static void computeAx(){
  long long E=0;
  for(int i=1;i<=N;i++){ long long s=0; for(int j=1;j<=N;j++) s+=A[i][j]*x[j]; Ax[i]=s; E+=x[i]*s; }
  curE=E;
}
static void saveBest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static inline void flip1(int j){
  int c=-2*x[j];
  for(int i=1;i<=N;i++) Ax[i]+=c*A[i][j];
  x[j]=-x[j];
}
static double tstart;
static double elapsed(){ return (double)(clock()-tstart)/CLOCKS_PER_SEC; }

/* best-improvement descent over 1- and 2-flip neighbourhoods */
static int descend2(){
  long long del[N+1];
  int any=0;
  for(;;){
    for(int j=1;j<=N;j++) del[j] = -4LL*x[j]*Ax[j];
    long long best=0; int bj=-1,bk=-1;
    for(int j=1;j<=N;j++) if(del[j]<best){ best=del[j]; bj=j; bk=-1; }
    for(int j=1;j<=N;j++) for(int k=j+1;k<=N;k++){
      long long d2 = del[j]+del[k]+8LL*A[j][k]*x[j]*x[k];
      if(d2<best){ best=d2; bj=j; bk=k; }
    }
    if(bj<0) break;
    any=1;
    curE+=best;
    if(bk<0) flip1(bj);
    else { flip1(bj); flip1(bk); }
  }
  return any;
}

int main(int argc,char**argv){
  memset(A,0,sizeof A);
  for(int d=1;d<=N;d++){
    int L=N/d;
    for(int i=1;i<=L;i++) for(int j=1;j<=L;j++) A[i*d][j*d] += L+1-(i>j?i:j);
  }
  unsigned long long seed = argc>1? strtoull(argv[1],0,10) : 1;
  double timebudget = argc>2? atof(argv[2]) : 10.0;
  const char* out = argc>3? argv[3] : "/work/v.txt";
  const char* inp = argc>4? argv[4] : NULL;
  int maxk = argc>5? atoi(argv[5]) : 3;
  rngstate ^= seed*2654435761ULL+0x9E3779B97F4A7C15ULL;
  for(int i=0;i<10;i++) xr();
  tstart=clock();

  int got=0;
  if(inp){ FILE*f=fopen(inp,"r");
    if(f){ char buf[8192]; int n=0;
      while(fgets(buf,sizeof buf,f)){ for(char*p=buf;*p;p++) if(*p=='+'||*p=='-'){ x[++n]= (*p=='+')?1:-1; } }
      fclose(f); got=(n==N); } }
  if(!got) for(int i=1;i<=N;i++) x[i]= (xr()&1)?1:-1;
  computeAx();
  descend2();
  bestE=curE; memcpy(bestx,x,sizeof(int)*(N+1)); saveBest(out);
  fprintf(stderr,"init E=%lld brute=%lld\n",bestE,bruteE());

  long long iters=0;
  while(elapsed()<timebudget){
    iters++;
    memcpy(x,bestx,sizeof(int)*(N+1));
    computeAx();
    int k=1+(int)(xr()%(unsigned)maxk);
    for(int t=0;t<k;t++){
      int j=1+(int)(xr()%N); flip1(j);
      if(xr()&1){ int kk=1+(int)(xr()%N); if(kk!=j) flip1(kk); }
    }
    descend2();
    if(curE<bestE){ bestE=curE; memcpy(bestx,x,sizeof(int)*(N+1)); saveBest(out); fprintf(stderr,"E=%lld it=%lld\n",bestE,iters); }
  }
  fprintf(stderr,"done bestE=%lld brute=%lld iters=%lld\n",bestE,bruteE(),iters);
  saveBest(out);
  printf("%lld\n",bestE);
  return 0;
}
