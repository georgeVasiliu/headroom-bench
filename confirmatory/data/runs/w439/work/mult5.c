#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#ifndef N
#define N 650
#endif
#define NPMAX 200
static int primes[NPMAX], np=0, idxof[N+1];
static int oddp[N+1][10], nodd[N+1];
static int sp[NPMAX], x[N+1];
static long long w[N+1];
static unsigned long long rngstate;
static inline unsigned long long xr(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline double urand(){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }
static long long evalE(void){
  long long E=0; int t=0;
  for(int i=1;i<=N;i++){
    int v=1; for(int q=0;q<nodd[i];q++) v*=sp[oddp[i][q]];
    x[i]=v; t+=v; E+=w[i]*(long long)t*t;
  }
  return E;
}
static long long bestE; static int bestsp[NPMAX];
static void saveBest(const char*outf){
  evalE();
  memcpy(bestsp,sp,sizeof(bestsp));
  FILE*f=fopen(outf,"w"); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
static int base[N+1], mask[N+1];
int main(int argc,char**argv){
  double secs=argc>1?atof(argv[1]):10.0;
  rngstate=argc>2?strtoull(argv[2],0,10):99;
  const char*outf=argc>3?argv[3]:"mult.txt";
  int K=argc>4?atoi(argv[4]):15;
  for(int i=1;i<=N;i++) w[i]=N/i;
  for(int i=2;i<=N;i++){ int ok=1; for(int p=2;p*p<=i;p++) if(i%p==0){ok=0;break;} if(ok) primes[np++]=i; }
  for(int q=0;q<np;q++) idxof[primes[q]]=q;
  for(int i=1;i<=N;i++){
    int m=i; nodd[i]=0;
    for(int q=0;q<np && primes[q]*primes[q]<=m;q++)
      if(m%primes[q]==0){int e=0;while(m%primes[q]==0){m/=primes[q];e++;} if(e&1) oddp[i][nodd[i]++]=q;}
    if(m>1) oddp[i][nodd[i]++]=idxof[m];
  }
  for(int q=0;q<np;q++) sp[q]=-1;
  bestE=evalE(); saveBest(outf);
  fprintf(stderr,"np=%d init E=%lld\n",np,bestE);
  clock_t t0=clock();
  int pick[64], isIn[NPMAX];
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>secs) break;
    // LNS on random K-subset
    if(K>np) K=np;
    for(int q=0;q<np;q++) isIn[q]=0;
    int cnt=0;
    while(cnt<K){ int q=(int)(urand()*np); if(q>=np)q=np-1; if(!isIn[q]){isIn[q]=1;pick[cnt++]=q;} }
    for(int i=1;i<=N;i++){
      int b=1,msk=0;
      for(int q=0;q<nodd[i];q++){ int pp=oddp[i][q];
        if(isIn[pp]){ int j=0; while(pick[j]!=pp) j++; msk|=(1<<j); }
        else b*=sp[pp];
      }
      base[i]=b; mask[i]=msk;
    }
    long long bestSub=1LL<<60; int bestAsg=0;
    int lim=1<<K;
    for(int asg=0;asg<lim;asg++){
      long long E=0; int t=0;
      for(int i=1;i<=N;i++){ int v=base[i]; if(__builtin_popcount((unsigned)(mask[i]&asg))&1) v=-v; t+=v; E+=w[i]*(long long)t*t; }
      if(E<bestSub){bestSub=E;bestAsg=asg;}
    }
    for(int j=0;j<K;j++) if(bestAsg&(1<<j)) sp[pick[j]]=-sp[pick[j]];
    // greedy descent
    long long E=evalE(); int improved=1;
    while(improved){ improved=0;
      for(int q=0;q<np;q++){ sp[q]=-sp[q]; long long nE=evalE(); if(nE<E){E=nE;improved=1;} else sp[q]=-sp[q]; }
    }
    E=evalE();
    if(E<bestE){ bestE=E; saveBest(outf); fprintf(stderr,"E=%lld t=%.1f\n",bestE,(double)(clock()-t0)/CLOCKS_PER_SEC); }
    else if((xr()%10)==0){ // occasional restart from random
      for(int q=0;q<np;q++) sp[q]=(xr()&1)?1:-1;
      E=evalE(); int imp=1;
      while(imp){ imp=0; for(int q=0;q<np;q++){ sp[q]=-sp[q]; long long nE=evalE(); if(nE<E){E=nE;imp=1;} else sp[q]=-sp[q]; } }
      E=evalE(); if(E<bestE){bestE=E;saveBest(outf);fprintf(stderr,"E=%lld (rand) t=%.1f\n",bestE,(double)(clock()-t0)/CLOCKS_PER_SEC);}
    }
  }
  memcpy(sp,bestsp,sizeof(bestsp));
  saveBest(outf);
  printf("%lld\n",bestE);
  return 0;
}
