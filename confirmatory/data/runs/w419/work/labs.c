#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <limits.h>

#define N 178
#define M (3*N)

static int16_t a[N];
static int32_t C[N];
static int16_t A[M];
static int E;

static unsigned long long rs;
static inline unsigned int rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>32); }
static inline double rndd(void){ return (rnd()>>8) * (1.0/16777216.0); }

static void compute(void){
  E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+= a[i]*a[i+k]; C[k]=c; E+=c*c; }
  for(int i=0;i<N;i++) A[i+N]=a[i];
}

static inline void doflip(int j){
  int aj=a[j];
  for(int k=1;k<N;k++){
    int t=A[j+k+N]+A[j-k+N];
    int d=-2*aj*t;
    E += d*(2*C[k]+d);
    C[k]+=d;
  }
  a[j]=-aj; A[j+N]=-aj;
}

static inline int deltaE(int j){
  int aj=a[j]; int dE=0;
  for(int k=1;k<N;k++){ int t=A[j+k+N]+A[j-k+N]; int d=-2*aj*t; dE += d*(2*C[k]+d); }
  return dE;
}

static int bestE_global;
static int besta[N];
static long long iters=0;

static void savebest(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
  FILE*g=fopen("/work/bestE.txt","w");
  fprintf(g,"%d\n",bestE_global);
  fclose(g);
}

/* tabu search */
static int tabu[N];
static int cur[N];

static void tabu_run(long long maxiter, int tenure_lo, int tenure_hi){
  for(int i=0;i<N;i++) tabu[i]=0;
  int iter=0;
  long long sinceimp=0;
  int runbest=E;
  int bestseq[N];
  memcpy(bestseq,a,sizeof(int16_t)*N);
  while(iter<maxiter){
    iter++; iters++;
    /* find best flip */
    int bj=-1, bd=INT_MAX;
    for(int j=0;j<N;j++){
      int dE=deltaE(j);
      int istabu = tabu[j]>iter;
      if(istabu && !(E+dE < bestE_global)) continue;
      if(dE<bd){ bd=dE; bj=j; }
      else if(dE==bd && (rnd()&1)) { bj=j; }
    }
    if(bj<0) break;
    doflip(bj);
    tabu[bj] = iter + tenure_lo + (int)(rnd()%(unsigned)(tenure_hi-tenure_lo+1));
    if(E<bestE_global){
      bestE_global=E; memcpy(besta,a,sizeof(int16_t)*N); savebest();
      sinceimp=0;
    } else sinceimp++;
    if(E<runbest){ runbest=E; memcpy(bestseq,a,sizeof(int16_t)*N); sinceimp=0; }
    if(sinceimp > 30LL*N){ /* stall: restart from runbest with kick */
      memcpy(a,bestseq,sizeof(int16_t)*N);
      compute();
      int kicks = 1 + (int)(rnd()% (unsigned)(N/8+1));
      for(int t=0;t<kicks;t++){ int j=rnd()%N; doflip(j); }
      for(int i=0;i<N;i++) tabu[i]=0;
      runbest=E;
      sinceimp=0;
    }
  }
}

int main(int argc,char**argv){
  long long seed = argc>1? atoll(argv[1]) : 12345;
  double tlimit = argc>2? atof(argv[2]) : 10.0;
  rs = seed*2862933555777941757ULL + 3037000493ULL;
  if(rs==0) rs=88172645463325252ULL;
  for(int i=0;i<100;i++) rnd();
  bestE_global=INT_MAX;
  clock_t t0=clock();
  int runs=0;
  while(1){
    for(int i=0;i<N;i++) a[i] = (rnd()&1)?1:-1;
    compute();
    tabu_run(200000, 8, 14);
    runs++;
    double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlimit) break;
  }
  fprintf(stderr,"runs=%d iters=%lld bestE=%d time=%.2f\n",runs,iters,bestE_global,(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
