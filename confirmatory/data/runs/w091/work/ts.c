#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178

static int a[N+2];      /* a[1..N] in {-1,1} */
static int C[N+2];      /* C[1..N-1] */
static int tabu[N+2];
static int bestA[N+2];
static long long bestE;

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static long long energy(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }

static void computeC(void){
  for(int k=1;k<N;k++){ int s=0; for(int i=1;i<=N-k;i++) s+=a[i]*a[i+k]; C[k]=s; }
}

static inline long long deltaE(int j){
  int aj=a[j];
  long long t=0;
  for(int k=1;k<N;k++){
    int s=0;
    int p=j-k; if(p>=1) s+=a[p];
    p=j+k; if(p<=N) s+=a[p];
    if(s) t += (long long)s*((long long)s - (long long)aj*C[k]);
  }
  return 4LL*t;
}

static inline void applyFlip(int j){
  int aj=a[j];
  for(int k=1;k<N;k++){
    int s=0;
    int p=j-k; if(p>=1) s+=a[p];
    p=j+k; if(p<=N) s+=a[p];
    C[k] += -2*aj*s;
  }
  a[j]=-aj;
}

static void saveBest(long long e){
  char path[256]; snprintf(path,sizeof path,"/work/best.txt");
  FILE*f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
}

int main(int argc,char**argv){
  double tlim = (argc>1)?atof(argv[1]):10.0;
  unsigned seed = (argc>2)?(unsigned)atoi(argv[2]):(unsigned)time(NULL);
  int tenureMin = (argc>3)?atoi(argv[3]):8;
  int tenureMax = (argc>4)?atoi(argv[4]):18;
  int maxIter  = (argc>5)?atoi(argv[5]):2000000;
  srand(seed);
  double t0=now();
  bestE = 1LL<<60;
  long long iters=0; int runs=0;
  int randInit = 1;
  while(now()-t0 < tlim){
    /* init */
    if(randInit || bestE==(1LL<<60)){
      for(int i=1;i<=N;i++) a[i] = (rand()&1)?1:-1;
    } else {
      for(int i=1;i<=N;i++) a[i]=bestA[i];
      int q = 3 + rand()%14;
      for(int t=0;t<q;t++){ int j=1+rand()%N; a[j]=-a[j]; }
    }
    computeC();
    long long E = energy();
    memset(tabu,0,sizeof tabu);
    long long runBest=E;
    for(int it=0; it<maxIter; it++){
      iters++;
      long long bd = 1LL<<62; int bj=-1;
      for(int j=1;j<=N;j++){
        long long d = deltaE(j);
        if(tabu[j]>it && E+d>=bestE) continue;
        if(d<bd || (d==bd && (rand()&1))){ bd=d; bj=j; }
      }
      if(bj<0){
        for(int j=1;j<=N;j++){ long long d=deltaE(j); if(d<bd){bd=d;bj=j;} }
      }
      applyFlip(bj);
      E += bd;
      tabu[bj] = it + tenureMin + rand()%(tenureMax-tenureMin+1);
      if(E<bestE){
        bestE=E; memcpy(bestA,a,sizeof a); saveBest(bestE);
        printf("E=%lld run=%d it=%lld t=%.2f\n",bestE,runs,iters,now()-t0); fflush(stdout);
      }
      if(E<runBest) runBest=E;
      if(now()-t0>=tlim) break;
    }
    runs++;
    if(runs>2) randInit=0;
  }
  printf("FINAL bestE=%lld iters=%lld runs=%d\n",bestE,iters,runs);
  return 0;
}
