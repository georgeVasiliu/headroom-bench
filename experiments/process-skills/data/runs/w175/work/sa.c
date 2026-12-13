#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <pthread.h>
#include <time.h>
#include <string.h>

#define N 178

static inline uint64_t rnd(uint64_t *s){
  uint64_t x = *s;
  x ^= x << 13; x ^= x >> 7; x ^= x << 17;
  *s = x; return x;
}
static inline double urand(uint64_t *s){ return (double)(rnd(s)>>11) * (1.0/9007199254740992.0); }

static pthread_mutex_t mtx = PTHREAD_MUTEX_INITIALIZER;
static int bestE = 1<<30;
static int bestA[N];
static double deadline;

static double now(void){
  struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
  return ts.tv_sec + 1e-9*ts.tv_nsec;
}

/* exponential table for x in [0, XMAX] step 1/TSCALE */
#define XMAX 40
#define TSCALE 64
static double exptab[XMAX*TSCALE+2];

typedef struct { int tid; long long L; } arg_t;

static void save_best(int E, int *A){
  pthread_mutex_lock(&mtx);
  if(E < bestE){
    bestE = E;
    memcpy(bestA, A, sizeof(bestA));
    FILE *f = fopen("best_seq.txt","w");
    for(int i=0;i<N;i++) fputc(A[i]>0?'+':'-', f);
    fputc('\n', f);
    fclose(f);
    fprintf(stderr, "E=%d  MF=%.4f score=%ld\n", E, (double)N*N/(2.0*E), (long)(15842000000LL/E));
  }
  pthread_mutex_unlock(&mtx);
}

static int evalE(int *a){
  int E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i<N-k;i++) c+=a[i]*a[i+k]; E+=c*c; }
  return E;
}

/* steepest descent to local min */
static int descend(int *A, int *C, int E){
  int d[N];
  for(;;){
    int bj=-1, bd=0;
    for(int j=1;j<N;j++){
      int aj=A[j], dE=0;
      for(int k=1;k<N;k++){
        int s=0;
        if(j-k>=0) s+=A[j-k];
        if(j+k<N) s+=A[j+k];
        int dk=-2*aj*s;
        dE += (2*C[k]+dk)*dk;
      }
      if(dE<bd){ bd=dE; bj=j; }
    }
    if(bj<0) break;
    int aj=A[bj];
    for(int k=1;k<N;k++){
      int s=0;
      if(bj-k>=0) s+=A[bj-k];
      if(bj+k<N) s+=A[bj+k];
      int dk=-2*aj*s;
      C[k]+=dk;
    }
    A[bj]=-aj;
    E+=bd;
  }
  return E;
}

static void* worker(void* p){
  arg_t* Ar=(arg_t*)p;
  uint64_t s = 0x9E3779B97F4A7C15ULL*(uint64_t)(Ar->tid+1) + 0x1234567ULL;
  for(int i=0;i<20;i++) rnd(&s);
  int A[N], C[N], d[N];
  long long L = Ar->L;
  while(now() < deadline){
    /* start point: random or perturbed best */
    if(bestE < (1<<29) && (rnd(&s)&1)){
      pthread_mutex_lock(&mtx); memcpy(A,bestA,sizeof A); pthread_mutex_unlock(&mtx);
      int np = 2 + (int)(rnd(&s)%8);
      for(int t=0;t<np;t++){ int j=1+(int)(rnd(&s)%(N-1)); A[j]=-A[j]; }
    } else {
      for(int i=0;i<N;i++) A[i] = (rnd(&s)&1)?1:-1;
    }
    A[0]=1;
    for(int k=1;k<N;k++){ int c=0; for(int i=0;i<N-k;i++) c+=A[i]*A[i+k]; C[k]=c; }
    int E=0; for(int k=1;k<N;k++) E+=C[k]*C[k];
    if(E<bestE) save_best(E,A);

    double T=6.0, alpha=pow(0.02/6.0, 1.0/(double)L);
    for(long long t=0;t<L;t++){
      int j = 1 + (int)(rnd(&s)%(N-1));
      int aj=A[j];
      int dE=0;
      int m = j < (N-1-j) ? j : (N-1-j);
      for(int k=1;k<=m;k++){
        int dk=-2*aj*(A[j-k]+A[j+k]);
        d[k]=dk; dE += (2*C[k]+dk)*dk;
      }
      if(j <= N-1-j){
        for(int k=j+1;k<N-j;k++){ int dk=-2*aj*A[j+k]; d[k]=dk; dE += (2*C[k]+dk)*dk; }
      } else {
        for(int k=N-j;k<=j;k++){ int dk=-2*aj*A[j-k]; d[k]=dk; dE += (2*C[k]+dk)*dk; }
      }
      int acc;
      if(dE<=0) acc=1;
      else {
        double x = (double)dE / T;
        if(x > (double)XMAX) acc=0;
        else {
          double p = exptab[(int)(x*TSCALE)];
          acc = (urand(&s) < p);
        }
      }
      if(acc){
        int kk = m;
        if(j<=N-1-j) kk = N-j-1; else kk = j;
        for(int k=1;k<=kk;k++) C[k]+=d[k];
        A[j]=-aj;
        E+=dE;
        if(E<bestE) save_best(E,A);
      }
      T*=alpha;
    }
    E = descend(A,C,E);
    if(E<bestE) save_best(E,A);
  }
  return NULL;
}

int main(int argc, char** argv){
  int nth = argc>1? atoi(argv[1]) : 4;
  double secs = argc>2? atof(argv[2]) : 10.0;
  long long L = argc>3? atoll(argv[3]) : 200000;
  for(int i=0;i<=XMAX*TSCALE;i++) exptab[i]=exp(-(double)i/TSCALE);
  deadline = now()+secs;
  pthread_t th[64]; arg_t ar[64];
  for(int i=0;i<nth;i++){ ar[i].tid=i; ar[i].L=L; pthread_create(&th[i],NULL,worker,&ar[i]); }
  for(int i=0;i<nth;i++) pthread_join(th[i],NULL);
  fprintf(stderr,"BEST E=%d MF=%.5f score=%ld\n", bestE, (double)N*N/(2.0*bestE), (long)(15842000000LL/bestE));
  printf("E=%d\n",bestE);
  return 0;
}
