#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>

#define N 178
static int a[N];
static int C[N];
static long long E;
static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rnd01(void){ return (rnd64()>>11)*(1.0/9007199254740992.0); }
static inline int rndint(int m){ return (int)(rnd64()%(unsigned)m); }

static long long compute(void){
  long long e=0;
  for(int k=1;k<N;k++){int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; e+=(long long)c*c;}
  return e;
}
static inline long long de_flip(int i){
  int ai=a[i]; long long dE=0;
  for(int k=1;k<N;k++){
    int s=0;
    if(i+k<N) s+=a[i+k];
    if(i-k>=0) s+=a[i-k];
    int d=-2*ai*s;
    if(d) dE += 2LL*C[k]*d + (long long)d*d;
  }
  return dE;
}
static inline void do_flip(int i){
  int ai=a[i];
  for(int k=1;k<N;k++){
    int s=0;
    if(i+k<N) s+=a[i+k];
    if(i-k>=0) s+=a[i-k];
    int d=-2*ai*s;
    C[k]+=d;
  }
  a[i]=-ai;
}

static int best_a[N]; static long long bestE=1LL<<62;

int main(int argc,char**argv){
  rs = argc>1?strtoull(argv[1],0,10):12345; if(!rs) rs=1;
  double TL = argc>2?atof(argv[2]):20.0;
  double T0 = argc>3?atof(argv[3]):150.0;
  double T1 = argc>4?atof(argv[4]):0.6;
  int sweeps = argc>5?atoi(argv[5]):300;
  clock_t t0=clock();
  long long iters=0;
  int run=0;
  while(1){
    run++;
    // random start
    for(int i=0;i<N;i++) a[i] = (rnd64()&1)?1:-1;
    E=compute();
    int S = sweeps;
    double T=T0;
    double cool = pow(T1/T0, 1.0/(double)(S*N));
    for(int s=0;s<S;s++){
      for(int j=0;j<N;j++){
        int i=rndint(N);
        long long d=de_flip(i);
        iters++;
        if(d<=0 || rnd01() < exp(-(double)d/T)) { do_flip(i); E+=d; }
        if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof(a)); }
      }
      T*=pow(cool,(double)N);
    }
    if(((double)(clock()-t0))/CLOCKS_PER_SEC > TL) break;
  }
  printf("runs=%d iters=%lld bestE=%lld F=%.4f\n",run,iters,bestE, (double)N*N/(2.0*(double)bestE));
  for(int i=0;i<N;i++) putchar(best_a[i]>0?'+':'-');
  putchar('\n');
  return 0;
}
