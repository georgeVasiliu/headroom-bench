#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178

static signed char a[N], bestA[N], runA[N];
static int C[N], g[N], tabu[N];
static unsigned long long rs;

static inline unsigned int xr(void){
  rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17;
  return (unsigned int)(rs >> 32);
}

static void computeC(void){
  for(int k=1;k<N;k++){ int s=0; for(int i=0;i<N-k;i++) s += (int)a[i]*a[i+k]; C[k]=s; }
}
static long long energyC(void){ long long e=0; for(int k=1;k<N;k++) e += (long long)C[k]*C[k]; return e; }

static inline void flipbit(int j){
  int aj=a[j];
  for(int k=1;k<N;k++){
    int s=0;
    if(j-k>=0) s += a[j-k];
    if(j+k<N) s += a[j+k];
    C[k] += -2*aj*s;
  }
  a[j] = (signed char)(-aj);
}

static inline void gains(void){
  for(int j=0;j<N;j++) g[j]=0;
  for(int k=1;k<N;k++){
    int ck = C[k];
    int lim1 = N-k;
    int m = (k<lim1)?k:lim1;
    for(int j=0;j<m;j++){ int s=a[j+k]; g[j] += 4*s*(s - ck*a[j]); }
    if(k<lim1){
      for(int j=k;j<lim1;j++){ int s=a[j-k]+a[j+k]; g[j] += 4*s*(s - ck*a[j]); }
    }
    int lo = (k>lim1)?k:lim1;
    for(int j=lo;j<N;j++){ int s=a[j-k]; g[j] += 4*s*(s - ck*a[j]); }
  }
}

static void saveBest(const char *path, long long E){
  FILE *f=fopen(path,"w");
  if(!f) return;
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-', f);
  fputc('\n', f);
  fclose(f);
}

int main(int argc,char**argv){
  unsigned seed = (argc>1)?(unsigned)strtoul(argv[1],0,10):1u;
  double tlim  = (argc>2)?atof(argv[2]):10.0;
  const char *out = (argc>3)?argv[3]:"best.txt";
  double t1 = (argc>4)?atof(argv[4]):0.0;  /* tabu tenure low factor */
  double t2 = (argc>5)?atof(argv[5]):0.0;
  long long maxiter = (argc>6)?atoll(argv[6]):20000;

  rs = (unsigned long long)seed*2862933555777941757ULL + 3037000493ULL;
  if(!rs) rs=88172645463325252ULL;
  for(int i=0;i<20;i++) xr();

  double tenureLo = (t1>0)?t1:0.4*N;
  double tenureHi = (t2>0)?t2:1.2*N;

  long long globalBest = (1LL<<62);
  /* try to load existing best */
  FILE *fi = fopen(out,"r");
  if(fi){
    char buf[1024]; size_t got=fread(buf,1,sizeof(buf)-1,fi); buf[got]=0; fclose(fi);
    char s[N+1]; int n=0;
    for(size_t i=0;i<got && n<N;i++){ if(buf[i]=='+'||buf[i]=='-') s[n++]=buf[i]; }
    if(n==N){
      for(int i=0;i<N;i++) bestA[i] = (s[i]=='+')?1:-1;
      memcpy(a,bestA,N);
      computeC();
      globalBest = energyC();
      printf("loaded start E=%lld\n", globalBest);
    }
  }

  clock_t start = clock();
  double lim = tlim;
  long long totalIters=0;
  long long runs=0;
  while(1){
    double el = (double)(clock()-start)/CLOCKS_PER_SEC;
    if(el > lim) break;
    /* start of a run */
    if(runs==0 && globalBest < (1LL<<61)){
      /* start from loaded best, perturbed */
      memcpy(a,bestA,N);
      int np = 1 + (int)(xr()% (unsigned)(N/6));
      for(int i=0;i<np;i++) a[xr()%N] = (signed char)((xr()&1)?1:-1);
    } else if(runs%7==6 && globalBest < (1LL<<61)){
      memcpy(a,bestA,N);
      int np = 2 + (int)(xr()% (unsigned)(N/4));
      for(int i=0;i<np;i++) a[xr()%N] = (signed char)((xr()&1)?1:-1);
    } else {
      for(int i=0;i<N;i++) a[i] = (signed char)((xr()&1)?1:-1);
    }
    computeC();
    long long E = energyC();
    long long runBest = E;
    memcpy(runA,a,N);
    for(int i=0;i<N;i++) tabu[i]=0;
    int tenureMin = (int)(tenureLo+0.5), tenureMax=(int)(tenureHi+0.5);
    if(tenureMax<=tenureMin) tenureMax=tenureMin+1;
    for(long long it=1; it<=maxiter; it++){
      gains();
      int bj=-1; int bg=1<<30;
      for(int j=0;j<N;j++){
        if(tabu[j] > it){
          /* tabu: allowed only by aspiration */
          if(E + g[j] < globalBest && g[j] < bg){ bj=j; bg=g[j]; }
        } else {
          if(g[j] < bg){ bj=j; bg=g[j]; }
        }
      }
      if(bj<0){ /* all tabu: pick least recently used */
        int bj2=0,bt=1<<30;
        for(int j=0;j<N;j++) if(tabu[j]<bt){bt=tabu[j];bj2=j;}
        bj=bj2;
      }
      flipbit(bj);
      E += g[bj];
      tabu[bj] = (int)(it + tenureMin + (int)(xr()%(unsigned)(tenureMax-tenureMin+1)));
      if(E < runBest){
        runBest = E; memcpy(runA,a,N);
        if(E < globalBest){
          globalBest = E; memcpy(bestA,a,N);
          saveBest(out,globalBest);
        }
      }
      totalIters++;
    }
    runs++;
    if((runs&15)==0){
      double el2=(double)(clock()-start)/CLOCKS_PER_SEC;
      printf("runs=%lld iters=%lld best=%lld  t=%.1f\n", runs, totalIters, globalBest, el2);
      fflush(stdout);
    }
  }
  printf("FINAL best=%lld runs=%lld iters=%lld\n", globalBest, runs, totalIters);
  saveBest(out,globalBest);
  return 0;
}
