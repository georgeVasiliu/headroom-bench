#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

static int N, M, MODE;
static int a[512];
static int C[512];
static long long E;
static int dtmp[512];

static uint64_t rs;
static inline uint64_t rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd() % (uint64_t)n); }

static long long compute_E(void){
  long long e=0;
  for(int k=1;k<N;k++) e += (long long)C[k]*C[k];
  return e;
}
static void recompute_C(void){
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; }
  E=compute_E();
}

/* delta for flipping variable p */
static inline long long calc_delta(int p){
  int j,m;
  if(MODE==0){ j=m=p; } else { j=p; m=N-1-p; }
  int aj=a[j];
  long long dE=0;
  if(j==m){
    for(int k=1;k<N;k++){
      int s=0;
      if(j-k>=0) s+=a[j-k];
      if(j+k<N) s+=a[j+k];
      int d=-2*aj*s;
      dtmp[k]=d;
      dE += 2*(long long)C[k]*d + (long long)d*d;
    }
  } else {
    int am=a[m], dmj=m-j;
    for(int k=1;k<N;k++){
      int sj=0, sm=0;
      if(j-k>=0) sj+=a[j-k];
      if(j+k<N) sj+=a[j+k];
      if(m-k>=0) sm+=a[m-k];
      if(m+k<N) sm+=a[m+k];
      int d=-2*(aj*sj+am*sm);
      if(k==dmj) d+=4*aj*am;
      dtmp[k]=d;
      dE += 2*(long long)C[k]*d + (long long)d*d;
    }
  }
  return dE;
}
static inline void apply_flip(int p){
  int j,m;
  if(MODE==0){ j=m=p; } else { j=p; m=N-1-p; }
  for(int k=1;k<N;k++) C[k]+=dtmp[k];
  a[j]=-a[j];
  if(j!=m) a[m]=-a[m];
}

static long long bestE;
static int besta[512];

static void save_best(const char *path){
  FILE *f=fopen(path,"w");
  for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-', f);
  fputc('\n', f);
  fclose(f);
}

int main(int argc, char**argv){
  N = argc>1? atoi(argv[1]) : 178;
  double tlimit = argc>2? atof(argv[2]) : 5.0;
  unsigned long long seed = argc>3? strtoull(argv[3],0,10) : 12345;
  const char *out = argc>4? argv[4] : "best.txt";
  MODE = argc>5? atoi(argv[5]) : 1;
  int tenure_base = argc>6? atoi(argv[6]) : 10;
  int tenure_var  = argc>7? atoi(argv[7]) : 8;
  rs = seed*2654435761ull + 88172645463325252ull; if(!rs) rs=1;
  for(int i=0;i<20;i++) rnd();
  M = (MODE==0)? N : N/2;

  bestE = (long long)1<<62;
  for(int p=0;p<N;p++) a[p] = (rnd()&1)?1:-1;
  if(MODE==1) for(int p=0;p<M;p++){ int q=N-1-p; a[q] = (((p+1)&1)? -1:1) * a[p]; }
  recompute_C();

  int tabu[512]; memset(tabu,0,sizeof(tabu));
  long long iters=0;
  long long stall=0;
  long long maxstall = argc>8? atoll(argv[8]) : (3000 + (long long)N*60);
  clock_t t0=clock();
  long long bestiter=0;
  while(1){
    if((iters & 255)==0){
      double el = (double)(clock()-t0)/CLOCKS_PER_SEC;
      if(el>tlimit) break;
    }
    long long bestd = (long long)1<<62; int bestv=-1;
    int bestdtmp[512];
    for(int p=0;p<M;p++){
      long long d = calc_delta(p);
      int isT = tabu[p] > iters;
      if(isT && !(E + d < bestE)) continue;
      if(d<bestd){ bestd=d; bestv=p; memcpy(bestdtmp,dtmp,sizeof(int)*N); }
    }
    if(bestv<0){ memset(tabu,0,sizeof(tabu)); continue; }
    memcpy(dtmp,bestdtmp,sizeof(int)*N);
    apply_flip(bestv);
    E += bestd;
    if((iters&1023)==0) E = compute_E();
    tabu[bestv] = iters + tenure_base + rndint(tenure_var);
    iters++;
    if(E<bestE){
      bestE=E;
      memcpy(besta,a,sizeof(int)*N);
      save_best(out);
      stall=0; bestiter=iters;
      if(bestE==0) break;
    } else stall++;
    if(stall>maxstall){
      /* random restart */
      for(int p=0;p<N;p++) a[p] = (rnd()&1)?1:-1;
      if(MODE==1) for(int p=0;p<M;p++){ int q=N-1-p; a[q] = (((p+1)&1)? -1:1) * a[p]; }
      recompute_C();
      memset(tabu,0,sizeof(tabu));
      stall=0;
    }
  }
  printf("N=%d mode=%d bestE=%lld iters=%lld\n", N, MODE, bestE, iters);
  save_best(out);
  return 0;
}
