#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
#define NPMAX 200
static int primes[NPMAX], np=0;
static int idxof[N+1];
static int oddp[N+1][10], nodd[N+1];
static int sp[NPMAX];
static int x[N+1];
static long long w[N+1];
static unsigned long long rngstate;
static inline unsigned long long xr(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline double urand(){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }
static long long evalE(void){
  long long E=0; int t=0;
  for(int i=1;i<=N;i++){
    int v=1;
    for(int q=0;q<nodd[i];q++) v*=sp[oddp[i][q]];
    x[i]=v; t+=v; E+=w[i]*(long long)t*t;
  }
  return E;
}
int main(int argc,char**argv){
  double secs=argc>1?atof(argv[1]):10.0;
  rngstate=argc>2?strtoull(argv[2],0,10):99;
  const char*outf=argc>3?argv[3]:"mult.txt";
  for(int i=1;i<=N;i++) w[i]=N/i;
  for(int i=2;i<=N;i++){ int ok=1; for(int p=2;p*p<=i;p++) if(i%p==0){ok=0;break;} if(ok) primes[np++]=i; }
  for(int q=0;q<np;q++) idxof[primes[q]]=q;
  for(int i=1;i<=N;i++){
    int m=i; nodd[i]=0;
    for(int q=0;q<np && primes[q]*primes[q]<=m;q++){
      if(m%primes[q]==0){ int e=0; while(m%primes[q]==0){m/=primes[q];e++;} if(e&1) oddp[i][nodd[i]++]=q; }
    }
    if(m>1) oddp[i][nodd[i]++]=idxof[m];
  }
  // greedy descent from current sp
  long long bestE=1LL<<60; int bestsp[NPMAX]; int bestx[N+1]; long long E;
  clock_t t0=clock(); long long evals=0;
  int cur[NPMAX];
  int restart=0;
  while(1){
    if((evals&255)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>secs) break; }
    if(restart==0 || (xr()%8)==0){
      for(int q=0;q<np;q++) sp[q]=(xr()&1)?1:-1;
      restart=1;
    } else {
      // perturb from best
      memcpy(sp,bestsp,sizeof(bestsp));
      int kk=1+(int)(urand()*4);
      for(int t=0;t<kk;t++){ int q=(int)(urand()*np); if(q>=np)q=np-1; sp[q]=-sp[q]; }
    }
    E=evalE(); evals++;
    int improved=1;
    while(improved){
      improved=0;
      for(int q=0;q<np;q++){
        sp[q]=-sp[q]; long long nE=evalE(); evals++;
        if(nE<E){ E=nE; improved=1; }
        else sp[q]=-sp[q];
      }
    }
    E=evalE(); evals++;
    if(E<bestE){ bestE=E; memcpy(bestsp,sp,sizeof(sp)); memcpy(bestx,x,sizeof(x));
      fprintf(stderr,"E=%lld evals=%lld t=%.1f\n",bestE,evals,(double)(clock()-t0)/CLOCKS_PER_SEC);
      FILE*f=fopen(outf,"w"); for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
    }
  }
  fprintf(stderr,"final best=%lld evals=%lld\n",bestE,evals);
  memcpy(sp,bestsp,sizeof(bestsp)); E=evalE(); if(E!=bestE) fprintf(stderr,"MISMATCH %lld\n",E);
  FILE*f=fopen(outf,"w"); for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
  printf("%lld\n",bestE);
  return 0;
}
