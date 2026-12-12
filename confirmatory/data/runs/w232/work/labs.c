#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <limits.h>

#define MAXN 202
static int n;
static int8_t a[MAXN];
static int32_t C[MAXN];   /* C[k], k=1..n-1 */
static int32_t T[MAXN];
static int32_t tabu[MAXN];

static uint64_t rngstate;
static inline uint32_t rnd(void){
  rngstate ^= rngstate<<13; rngstate ^= rngstate>>7; rngstate ^= rngstate<<17;
  return (uint32_t)(rngstate>>32);
}
static inline uint32_t rndn(uint32_t m){ return rnd()%m; }

static long long energy(void){
  long long e=0;
  for(int k=1;k<n;k++) e += (long long)C[k]*C[k];
  return e;
}
static void recompute_C(void){
  for(int k=1;k<n;k++){
    int32_t s=0;
    for(int i=0;i+k<n;i++) s += (int32_t)a[i]*a[i+k];
    C[k]=s;
  }
}
static void computeT(void){
  for(int j=0;j<n;j++){
    int32_t t=0;
    for(int k=1;k<=j;k++) t += (int32_t)a[j-k]*C[k];
    for(int k=1;k<n-j;k++) t += (int32_t)a[j+k]*C[k];
    T[j]=t;
  }
}
/* delta energy if flip position j (0-based) */
static inline int32_t deltaE(int j){
  int m = j < n-1-j ? j : n-1-j;
  return -4*(int32_t)a[j]*T[j] + 4*(n-1) + 8*m;
}
static void flip(int j){
  int aj = a[j];
  for(int k=1;k<=j;k++) C[k] += -2*aj*(int32_t)a[j-k];
  for(int k=1;k<n-j;k++) C[k] += -2*aj*(int32_t)a[j+k];
  a[j] = -aj;
}

static char bestseq[MAXN];
static long long bestE = LLONG_MAX;
static const char *outpath;

static void savebest(long long E){
  FILE *f=fopen(outpath,"w");
  if(!f) return;
  for(int i=0;i<n;i++) fputc(a[i]>0?'+':'-', f);
  fputc('\n', f);
  fclose(f);
}

int main(int argc,char**argv){
  n = 178;
  double tlimit = 30.0;
  uint64_t seed = 12345;
  int tenure_lo = 10, tenure_hi = 20;
  long long iter_per_restart = 0;
  int mode = 0; /* 0 random init, 1 skew init, 2 load from file argv[6] */
  outpath = "/work/best_seq.txt";
  if(argc>1) tlimit = atof(argv[1]);
  if(argc>2) seed = strtoull(argv[2],0,10);
  if(argc>3) tenure_lo = atoi(argv[3]);
  if(argc>4) tenure_hi = atoi(argv[4]);
  if(argc>5) iter_per_restart = atoll(argv[5]);
  if(argc>6) mode = atoi(argv[6]);
  if(argc>7) outpath = argv[7];
  rngstate = seed*2654435761u + 88172645463325252ULL;
  if(rngstate==0) rngstate=1;
  for(int i=0;i<10;i++) rnd();
  if(iter_per_restart<=0) iter_per_restart = 100LL*n;

  clock_t t0 = clock();
  long long totaliters=0;
  long long restarts=0;
  /* try to load incumbent best file if exists to seed global best */
  long long incumbentE = LLONG_MAX;
  char incseq[MAXN];
  {
    FILE *f=fopen(outpath,"r");
    if(f){
      int c, cnt=0;
      while((c=fgetc(f))!=EOF && cnt<n){
        if(c=='+') incseq[cnt++]=1;
        else if(c=='-') incseq[cnt++]=-1;
      }
      fclose(f);
      if(cnt==n){
        for(int i=0;i<n;i++) a[i]=incseq[i];
        recompute_C();
        incumbentE = energy();
      }
    }
  }

  while(1){
    if(((double)(clock()-t0))/CLOCKS_PER_SEC > tlimit) break;
    /* init */
    if(mode==1){
      /* skew symmetric: a[n-1-i] = (-1)^i * a[i] ; random first half */
      for(int i=0;i<(n+1)/2;i++) a[i] = (rnd()&1)?1:-1;
      for(int i=0;i<n/2;i++) a[n-1-i] = ((i%2==0)? 1 : -1) * a[i];
    } else if(mode==2 && incumbentE<LLONG_MAX){
      for(int i=0;i<n;i++) a[i]=incseq[i];
      /* random perturbation */
      int p = 2 + rndn(n/8);
      for(int t=0;t<p;t++){ int j=rndn(n); a[j]=-a[j]; }
    } else {
      for(int i=0;i<n;i++) a[i] = (rnd()&1)?1:-1;
    }
    recompute_C();
    long long E = energy();
    long long runbest = E;
    for(int i=0;i<n;i++) tabu[i]=0;
    for(long long it=1; it<=iter_per_restart; it++){
      computeT();
      int bj=-1; int32_t bd=INT_MAX;
      for(int j=0;j<n;j++){
        int32_t d = deltaE(j);
        if(tabu[j] >= it){
          /* tabu: only allow with aspiration */
          if(!(E + d < runbest)) continue;
        }
        if(d < bd){ bd=d; bj=j; }
      }
      if(bj<0){
        /* all tabu: pick best ignoring tabu */
        for(int j=0;j<n;j++){ int32_t d=deltaE(j); if(d<bd){bd=d;bj=j;} }
      }
      flip(bj);
      E += bd;
      tabu[bj] = (int32_t)(it + tenure_lo + rndn(tenure_hi-tenure_lo+1));
      if(E < runbest){
        runbest = E;
        if(E < bestE){
          bestE = E;
          for(int i=0;i<n;i++) bestseq[i]= a[i];
          savebest(E);
        }
        if(E < incumbentE){ incumbentE = E; for(int i=0;i<n;i++) incseq[i]=a[i]; }
      }
      totaliters++;
    }
    restarts++;
    if(((double)(clock()-t0))/CLOCKS_PER_SEC > tlimit) break;
  }
  double el = ((double)(clock()-t0))/CLOCKS_PER_SEC;
  fprintf(stderr,"best E=%lld  iters=%lld restarts=%lld time=%.2f rate=%.0f/s\n",
          bestE, totaliters, restarts, el, totaliters/el);
  /* also print best sequence */
  printf("E %lld\n", bestE);
  for(int i=0;i<n;i++) putchar(bestseq[i]>0?'+':'-');
  putchar('\n');
  return 0;
}
