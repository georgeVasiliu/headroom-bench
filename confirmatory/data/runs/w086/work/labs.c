#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define MAXN 512
#define OFF 600
static int N, M, MODE;
static int a[MAXN+2];
static int ap[1400];
static int C[MAXN+2];
static long long E;

static double TL;
static struct timespec T0;
static double now(void){
  struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
  return (t.tv_sec-T0.tv_sec)+(t.tv_nsec-T0.tv_nsec)*1e-9;
}

static void recompute(void){
  int k,i;
  for(k=1;k<N;k++){ int c=0; for(i=1;i+k<=N;i++) c+=a[i]*a[i+k]; C[k]=c; }
  E=0; for(k=1;k<N;k++) E+=(long long)C[k]*C[k];
}

/* flip bit i, update C and E, return delta E */
static inline long long flip(int i){
  int ai=a[i]; long long dE=0; int k;
  const int *p = ap+OFF+i;
  for(k=1;k<N;k++){
    int x = p[k]+p[-k];
    int d = -2*ai*x;
    dE += 2*(long long)C[k]*d + (long long)d*d;
    C[k]+=d;
  }
  a[i]=-ai; ap[OFF+i]=-ai; E+=dE;
  return dE;
}

/* delta of flipping i, without applying */
static inline long long delta(int i){
  int ai=a[i]; long long s=0; int cnt=0,k;
  const int *p = ap+OFF+i;
  for(k=1;k<N;k++){
    int x = p[k]+p[-k];
    if(x){ s += (long long)C[k]*x; cnt++; }
  }
  return -4LL*ai*s + 16LL*cnt;
}

static void sync_ap(void){ int i; for(i=0;i<1400;i++) ap[i]=0; for(i=1;i<=N;i++) ap[OFF+i]=a[i]; }

static int bestSeq[MAXN+2];
static long long bestE;

static void saveBest(const char*path){
  FILE*f=fopen(path,"w");
  int i; for(i=1;i<=N;i++) fputc(a[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}

/* move list: each move is one or two positions */
static int mv1[300], mv2[300], nmv;

static void build_moves(void){
  int i; nmv=0;
  if(MODE==0){ for(i=1;i<=N;i++){ mv1[nmv]=i; mv2[nmv]=0; nmv++; } }
  else { for(i=1;i<=M;i++){ mv1[nmv]=i; mv2[nmv]=N+1-i; nmv++; } }
}

static long long try_move(int t){
  int i=mv1[t], j=mv2[t];
  if(j==0) return delta(i);
  long long d1=flip(i), d2=flip(j);
  flip(i); flip(j);
  return d1+d2;
}

static void apply_move(int t){
  int i=mv1[t], j=mv2[t];
  flip(i); if(j) flip(j);
}

static void init_random(void){
  int i;
  if(MODE==0){ for(i=1;i<=N;i++) a[i]=(rand()&1)?1:-1; }
  else {
    int b[MAXN];
    for(i=1;i<=M;i++) b[i]=(rand()&1)?1:-1;
    for(i=1;i<=M;i++){ a[i]=b[i]; a[N+1-i] = (i&1)? b[i] : -b[i]; }
  }
  sync_ap(); recompute();
}

/* steepest descent */
static void descend(void){
  for(;;){
    int t, bt=-1; long long bd=0;
    for(t=0;t<nmv;t++){ long long d=try_move(t); if(d<bd){bd=d;bt=t;} }
    if(bt<0) return;
    apply_move(bt);
  }
}

static int tabu[300];

static void report(double t){
  fprintf(stderr,"t=%.1f best=%lld\n",t,bestE);
}

int main(int argc,char**argv){
  int seed=atoi(argv[1]); TL=atof(argv[2]); MODE=atoi(argv[3]); const char*out=argv[4];
  int tenure_lo = argc>5?atoi(argv[5]):5, tenure_hi=argc>6?atoi(argv[6]):15;
  int runlen = argc>7?atoi(argv[7]):20000;
  clock_gettime(CLOCK_MONOTONIC,&T0);
  N=178; M=N/2;
  srand(seed);
  build_moves();
  bestE=LLONG_MAX;
  long long runs=0;
  while(now()<TL){
    init_random();
    /* short descent first */
    descend();
    if(E<bestE){ bestE=E; saveBest(out); }
    int t,i; for(t=0;t<nmv;t++) tabu[t]=0;
    long long iters=0, localbest=E;
    while(iters<runlen && now()<TL){
      iters++;
      long long bd=LLONG_MAX; int bt=-1;
      for(t=0;t<nmv;t++){
        long long d=try_move(t);
        if(tabu[t]>iters && !(E+d<bestE)) continue;
        if(d<bd){bd=d;bt=t;}
      }
      if(bt<0){ /* all tabu: pick random */
        bt=rand()%nmv;
      }
      apply_move(bt);
      tabu[bt]=iters+tenure_lo+rand()%(tenure_hi-tenure_lo+1);
      if(E<bestE){ bestE=E; saveBest(out); }
      if(E<localbest) localbest=E;
    }
    runs++;
    if(getenv("VERBOSE")) fprintf(stderr,"run %lld best=%lld E=%lld\n",runs,bestE,E);
  }
  fprintf(stderr,"done runs=%lld best=%lld\n",runs,bestE);
  return 0;
}
