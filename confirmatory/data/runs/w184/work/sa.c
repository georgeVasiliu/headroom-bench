#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
static int a[N];
static int C[N]; /* C[1..N-1] */
static long long E;
static int dlt[N];

static unsigned long long rs;
static inline unsigned long long rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void init_rand(void){
  int i;
  for(i=0;i<N;i++) a[i] = (rnd()&1)?1:-1;
}
static void compute_all(void){
  int i,k; E=0;
  for(k=1;k<N;k++){
    int c=0;
    for(i=0;i+k<N;i++) c += a[i]*a[i+k];
    C[k]=c; E += (long long)c*c;
  }
}
static inline long long flip_dE(int i){
  int ai=a[i]; long long dE=0; int k;
  for(k=1;k<N;k++){
    int d=0;
    if(i-k>=0) d -= 2*ai*a[i-k];
    if(i+k<N)  d -= 2*ai*a[i+k];
    dlt[k]=d;
    if(d) dE += 2LL*C[k]*d + (long long)d*d;
  }
  return dE;
}
static inline void do_flip(int i){
  int k; int ai=a[i];
  a[i]=-ai;
  for(k=1;k<N;k++){ if(dlt[k]) C[k]+=dlt[k]; }
  E = 0;
  for(k=1;k<N;k++) E += (long long)C[k]*C[k];
}
static void do_flip2(int i){
  int k;
  for(k=1;k<N;k++){ if(dlt[k]) C[k]+=dlt[k]; }
  a[i]=-a[i];
  E=0; for(k=1;k<N;k++) E += (long long)C[k]*C[k];
}

static int best[N]; static long long bestE = (1LL<<62);

static void save(const char*path){
  FILE*f=fopen(path,"w"); int i;
  for(i=0;i<N;i++) fputc(best[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
  long long seed = argc>1?atoll(argv[1]):12345;
  double T0 = argc>2?atof(argv[2]):3.0;
  double T1 = argc>3?atof(argv[3]):0.05;
  long long steps = argc>4?atoll(argv[4]):1000000; /* flips per run */
  int runs = argc>5?atoi(argv[5]):1000;
  const char*out = argc>6?argv[6]:"best.txt";
  double tlimit = argc>7?atof(argv[7]):1e18;
  clock_t t0=clock();
  rs = (unsigned long long)seed*2862933555777941757ULL + 3037000493ULL;
  if(!rs) rs=88172645463325252ULL;
  { int i; for(i=0;i<100;i++) rnd(); }

  double expTab[4001];
  int r;
  for(r=0;r<runs;r++){
    if(((double)(clock()-t0))/CLOCKS_PER_SEC > tlimit) break;
    init_rand(); compute_all();
    long long it;
    double T=T0, cool=pow(T1/T0, 1.0/(double)steps);
    for(it=0; it<steps; it++){
      int i = (int)(rnd()%(unsigned)N);
      long long dE = flip_dE(i);
      int acc=0;
      if(dE<=0) acc=1;
      else {
        double p = exp(-(double)dE/T);
        if(rndd() < p) acc=1;
      }
      if(acc){ do_flip2(i); }
      if(E<bestE){ bestE=E; memcpy(best,a,sizeof(a)); save(out);
        fprintf(stderr,"run %d it %lld E=%lld F=%.4f\n", r, it, E, (double)N*N/(2.0*E)); }
      T*=cool;
      if(0){
        int q; for(q=0;q<4001;q++) expTab[q]=exp(-(double)q/T);
      }
    }
  }
  fprintf(stderr,"best E=%lld\n",bestE);
  return 0;
}
