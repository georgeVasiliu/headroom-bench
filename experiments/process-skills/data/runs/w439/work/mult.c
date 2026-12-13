#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int primes[200], np=0;
static int fac[N+1][10], fexp[N+1][10], nf[N+1];
static int sp[200]; // sign for each prime
static int x[N+1];
static long long w[N+1];
static unsigned long long rngstate;
static inline unsigned long long xr(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }
static inline double urand(){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }
static long long evalE(void){
  long long E=0; int t=0;
  for(int i=1;i<=N;i++){
    int v=1;
    for(int q=0;q<nf[i];q++){ if(fexp[i][q]&1) v*=sp[fac[i][q]]; }
    x[i]=v; t+=v; E+=w[i]*(long long)t*t;
  }
  return E;
}
int main(int argc,char**argv){
  double secs=argc>1?atof(argv[1]):5.0;
  rngstate=argc>2?strtoull(argv[2],0,10):99;
  const char*outf=argc>3?argv[3]:"mult.txt";
  for(int i=1;i<=N;i++) w[i]=N/i;
  for(int i=2;i<=N;i++){
    int m=i,ok=1;
    for(int p=2;p*p<=m;p++) if(m%p==0){ok=0;break;}
    if(ok) primes[np++]=i;
  }
  for(int i=1;i<=N;i++){
    int m=i; nf[i]=0;
    for(int q=0;q<np && primes[q]*primes[q]<=m;q++){
      if(m%primes[q]==0){ int e=0; while(m%primes[q]==0){m/=primes[q];e++;}
        fac[i][nf[i]]=q; fexp[i][nf[i]]=e; nf[i]++; }
    }
    if(m>1){ for(int q=0;q<np;q++) if(primes[q]==m){ fac[i][nf[i]]=q; fexp[i][nf[i]]=1; nf[i]++; break; } }
  }
  for(int q=0;q<np;q++) sp[q]=-1;
  long long E=evalE();
  long long bestE=E; int bestsp[200]; memcpy(bestsp,sp,sizeof(sp));
  int bestx[N+1]; memcpy(bestx,x,sizeof(x));
  fprintf(stderr,"init(np=%d) E=%lld\n",np,E);
  clock_t t0=clock();
  long long iters=0;
  while(1){
    if((iters&1023)==0){ if((double)(clock()-t0)/CLOCKS_PER_SEC>secs) break; }
    int q=(int)(urand()*np); if(q>=np)q=np-1;
    sp[q]=-sp[q];
    long long nE=evalE();
    if(nE<=E || urand()<exp(-(double)(nE-E)/ (0.02*E+1.0)) ){ E=nE;
      if(E<bestE){bestE=E;memcpy(bestsp,sp,sizeof(sp));memcpy(bestx,x,sizeof(x));}
    } else sp[q]=-sp[q];
    iters++;
  }
  fprintf(stderr,"iters=%lld best=%lld\n",iters,bestE);
  FILE*f=fopen(outf,"w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  return 0;
}
