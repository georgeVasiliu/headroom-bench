#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

static int N;
static int a[512];
static int C[512];
static long long E;
static uint32_t *stamp;
static uint32_t walkid=0;
#define MAXE (3000000)

static uint64_t rs;
static inline uint64_t rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static inline int rndint(int n){ return (int)(rnd() % (uint64_t)n); }

static long long compute_E(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }
static void recompute_C(void){ for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;} E=compute_E(); }

static long long bestE; static int besta[512];
static void save_best(const char*p){ FILE*f=fopen(p,"w"); for(int i=0;i<N;i++) fputc(besta[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }

static inline long long calc_delta_j(int j){
  int aj=a[j]; long long dE=0;
  for(int k=1;k<N;k++){
    int s=0;
    if(j-k>=0) s+=a[j-k];
    if(j+k<N) s+=a[j+k];
    int d=-2*aj*s;
    dE += 2*(long long)C[k]*d + (long long)d*d;
  }
  return dE;
}
static inline void apply_j(int j){
  int aj=a[j];
  for(int k=1;k<N;k++){
    int s=0;
    if(j-k>=0) s+=a[j-k];
    if(j+k<N) s+=a[j+k];
    C[k] += -2*aj*s;
  }
  a[j]=-a[j];
}

int main(int argc,char**argv){
  N = argc>1?atoi(argv[1]):178;
  double tlimit = argc>2?atof(argv[2]):5.0;
  unsigned long long seed = argc>3?strtoull(argv[3],0,10):1;
  const char*out = argc>4?argv[4]:"best.txt";
  int lim = argc>5?atoi(argv[5]):10;
  rs = seed*2654435761ull+88172645463325252ull; if(!rs)rs=1; for(int i=0;i<20;i++) rnd();
  stamp = calloc(MAXE,sizeof(uint32_t));
  bestE = (long long)1<<62;
  clock_t t0=clock();
  long long walks=0, steps=0;
  while(1){
    if((walks&15)==0){ double el=(double)(clock()-t0)/CLOCKS_PER_SEC; if(el>tlimit) break; }
    /* new walk */
    walkid++;
    for(int p=0;p<N;p++) a[p]=(rnd()&1)?1:-1;
    recompute_C();
    if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(int)*N); save_best(out); }
    stamp[E]=walkid;
    int tries=0;
    int limit = lim*N;
    while(1){
      int j=rndint(N);
      long long d=calc_delta_j(j);
      long long newE=E+d;
      steps++;
      if(newE>=0 && newE<MAXE && stamp[newE]!=walkid){
        apply_j(j); E=newE; stamp[E]=walkid; tries=0;
        if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(int)*N); save_best(out); if(bestE==0) goto done; }
      } else {
        tries++;
        if(tries>limit) break;
      }
    }
    walks++;
  }
done:
  printf("N=%d bestE=%lld walks=%lld steps=%lld\n",N,bestE,walks,steps);
  save_best(out);
  return 0;
}
