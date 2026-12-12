#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include <time.h>
#define N 650
static int primes[N]; static int np;
static int8_t sgn[N];        /* sign per prime index */
static int8_t x[N+1];
static int w[N+1];
static int64_t E, bestE;
static int8_t bestx[N+1];
static uint64_t rs=1234567891011ULL;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static int pidx[N+1];
static void build(void){
  int i,j;
  static int comp[N+1];
  np=0;
  for(i=2;i<=N;i++) if(!comp[i]){ pidx[i]=np; primes[np++]=i; for(j=i*i;j<=N;j+=i) comp[j]=1; }
  for(i=1;i<=N;i++) w[i]=N/i;
}
static void buildx(void){
  int n,p;
  x[1]=1;
  for(n=2;n<=N;n++){
    /* find a prime factor */
    for(p=2;p*p<=n;p++) if(n%p==0) break;
    int xi;
    if(p*p>n) xi=sgn[pidx[n]]; else xi=sgn[pidx[p]]*x[n/p];
    x[n]=xi;
  }
}
static int64_t evalE(void){
  int64_t M=0,e=0; int m;
  for(m=1;m<=N;m++){ M+=x[m]; e+= (int64_t)w[m]*M*M; }
  return e;
}
static void savebest(void){
  if(E<bestE){ bestE=E; memcpy(bestx,x,N+1);
    FILE*f=fopen("/work/mult.txt","w");
    for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
  }
}
int main(int argc,char**argv){
  double tlimit=argc>1?atof(argv[1]):5.0;
  unsigned long seed=argc>2?strtoul(argv[2],0,10):1;
  rs=seed*6364136223846793005ULL+1442695040888963407ULL;
  build(); bestE=(int64_t)1<<62;
  clock_t t0=clock();
  long iters=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlimit) break;
    /* random start */
    for(int i=0;i<np;i++) sgn[i]=(rnd()&1)?1:-1;
    buildx(); E=evalE();
    /* SA */
    double T=40.0, fac=pow(0.02/40.0, 1.0/20000.0);
    for(int it=0;it<20000;it++){
      int p=(int)(rnd()%(uint64_t)np);
      sgn[p]=-sgn[p]; buildx(); int64_t ne=evalE();
      int64_t d=ne-E;
      if(d<=0 || rndd()<exp(-(double)d/T)){ E=ne; if(E<bestE) savebest(); }
      else sgn[p]=-sgn[p];
      T*=fac; iters++;
    }
    /* descent */
    int any=1;
    while(any){ any=0;
      for(int p=0;p<np;p++){ sgn[p]=-sgn[p]; buildx(); int64_t ne=evalE();
        if(ne<E){ E=ne; any=1; if(E<bestE) savebest(); } else sgn[p]=-sgn[p]; }
    }
    if(E<bestE) savebest();
  }
  fprintf(stderr,"mult bestE=%lld\n",(long long)bestE);
  printf("%lld\n",(long long)bestE);
  return 0;
}
