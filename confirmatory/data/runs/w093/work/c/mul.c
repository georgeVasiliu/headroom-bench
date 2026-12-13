#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#define N 650
static int primes[200],np,spf[N+1];
static int sv[N+1],x[N+1],bestx[N+1],curx[N+1];
static long long bestE;
static unsigned long long rs;
static inline unsigned long long rnd64(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(){ return (rnd64()>>11)*(1.0/9007199254740992.0); }
static void buildx(){ x[1]=1; for(int i=2;i<=N;i++) x[i]=x[i/spf[i]]*sv[spf[i]]; }
static long long eval(){ buildx(); long long P=0,e=0; for(int m=1;m<=N;m++){P+=x[m]; e+=P*P*(N/m);} return e; }
static void save(const char*p){FILE*f=fopen(p,"w");for(int i=1;i<=N;i++)fputc(bestx[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
int main(int argc,char**argv){
  const char*out=argc>1?argv[1]:"/work/mul.txt";
  double secs=argc>2?atof(argv[2]):3.0;
  rs=argc>3?strtoull(argv[3],0,10):987654321ULL;
  for(int i=2;i<=N;i++) spf[i]=i;
  for(int i=2;i*i<=N;i++) if(spf[i]==i) for(int j=i*i;j<=N;j+=i) if(spf[j]==j) spf[j]=i;
  np=0; for(int i=2;i<=N;i++) if(spf[i]==i) primes[np++]=i;
  bestE=1LL<<60;
  long long budget=(long long)(secs*2.0e6);
  long long done=0; int round=0;
  while(done<budget){
    round++;
    for(int i=0;i<np;i++) sv[primes[i]] = (rnd64()&1)?1:-1;
    long long cur=eval();
    // SA then greedy
    double T0=400,T1=1;
    int iters=400000;
    for(int it=0;it<iters;it++){
      double T=T0*pow(T1/T0,(double)it/iters);
      int p=primes[rnd64()%np];
      sv[p]=-sv[p]; long long e=eval();
      long long d=e-cur;
      if(d<=0||urand()<exp(-(double)d/T)) cur=e; else sv[p]=-sv[p];
    }
    done+=iters;
    // greedy polish
    int imp=1;
    while(imp){ imp=0;
      for(int i=0;i<np;i++){int p=primes[i]; sv[p]=-sv[p]; long long e=eval(); if(e<cur){cur=e;imp=1;} else sv[p]=-sv[p];}
    }
    if(cur<bestE){bestE=cur; buildx(); memcpy(bestx,x,sizeof(x)); save(out);}
  }
  printf("BEST %lld rounds %d\n",bestE,round);
  return 0;
}
