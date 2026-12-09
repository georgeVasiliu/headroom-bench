#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178
#define MAXP 64

static int C[N], g[N], tabu[N];
static unsigned long long rs;
static long long globalBest = (1LL<<62);
static signed char bestA[N];
static const char *outpath = "best.txt";
static long long totalLS = 0, totalIt = 0;

static inline unsigned int xr(void){
  rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17;
  return (unsigned int)(rs >> 32);
}

static void computeC(const signed char *a){
  for(int k=1;k<N;k++){ int s=0; for(int i=0;i<N-k;i++) s += (int)a[i]*a[i+k]; C[k]=s; }
}
static long long energyC(void){ long long e=0; for(int k=1;k<N;k++) e += (long long)C[k]*C[k]; return e; }

static inline void flipbit(signed char *a, int j){
  int aj=a[j];
  for(int k=1;k<N;k++){
    int s=0;
    if(j-k>=0) s += a[j-k];
    if(j+k<N) s += a[j+k];
    C[k] += -2*aj*s;
  }
  a[j] = (signed char)(-aj);
}

static inline void gains(const signed char *a){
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

static void saveBest(void){
  FILE *f=fopen(outpath,"w");
  if(!f) return;
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-', f);
  fputc('\n', f);
  fclose(f);
}

/* Tabu search. s is modified in place. Returns best energy found; bestSeq holds that sequence. */
static long long ts_search(signed char *s, long long E, int maxit, int stag,
                           int tlo, int thi, signed char *bestSeq){
  long long runBest = E;
  memcpy(bestSeq, s, N);
  for(int i=0;i<N;i++) tabu[i]=0;
  int lastImp = 0;
  int span = thi - tlo + 1; if(span<1) span=1;
  for(int it=1; it<=maxit; it++){
    gains(s);
    int bj=-1, bg=1<<30;
    for(int j=0;j<N;j++){
      int gj = g[j];
      if(tabu[j] > it){
        if(E + gj < globalBest && gj < bg){ bj=j; bg=gj; }
      } else {
        if(gj < bg){ bj=j; bg=gj; }
      }
    }
    if(bj<0){
      int bt=1<<30;
      for(int j=0;j<N;j++){ if(tabu[j]<bt){ bt=tabu[j]; bj=j; } }
    }
    flipbit(s, bj);
    E += g[bj];
    tabu[bj] = it + tlo + (int)(xr()%(unsigned)span);
    totalIt++;
    if(E < runBest){
      runBest = E; memcpy(bestSeq, s, N); lastImp = it;
      if(E < globalBest){ globalBest = E; memcpy(bestA, s, N); saveBest(); }
    }
    if(it - lastImp > stag) break;
  }
  return runBest;
}

typedef struct { signed char s[N]; long long E; } Ind;
static Ind pop[MAXP];

static int hdist(const signed char *x, const signed char *y){
  int d=0; for(int i=0;i<N;i++) if(x[i]!=y[i]) d++;
  return d;
}

int main(int argc,char**argv){
  unsigned seed = (argc>1)?(unsigned)strtoul(argv[1],0,10):1u;
  double tlim  = (argc>2)?atof(argv[2]):10.0;
  if(argc>3) outpath = argv[3];
  int P = (argc>4)?atoi(argv[4]):12;
  int maxit = (argc>5)?atoi(argv[5]):2000;
  int stag  = (argc>6)?atoi(argv[6]):400;
  double tlo_f = (argc>7)?atof(argv[7]):0.5;
  double thi_f = (argc>8)?atof(argv[8]):1.0;
  if(P>MAXP) P=MAXP;

  rs = (unsigned long long)seed*2862933555777941757ULL + 3037000493ULL;
  if(!rs) rs=88172645463325252ULL;
  for(int i=0;i<20;i++) xr();

  int tlo = (int)(tlo_f*N); if(tlo<1) tlo=1;
  int thi = (int)(thi_f*N); if(thi<tlo) thi=tlo;

  /* load existing best if present */
  FILE *fi=fopen(outpath,"r");
  if(fi){
    char buf[2048]; size_t got=fread(buf,1,sizeof(buf)-1,fi); buf[got]=0; fclose(fi);
    char s[N+1]; int n=0;
    for(size_t i=0;i<got && n<N;i++){ if(buf[i]=='+'||buf[i]=='-') s[n++]=buf[i]; }
    if(n==N){
      for(int i=0;i<N;i++) bestA[i] = (s[i]=='+')?1:-1;
      computeC(bestA);
      globalBest = energyC();
      printf("loaded E=%lld\n", globalBest);
    }
  }

  clock_t start=clock();
  signed char tmp[N];
  /* init population */
  for(int p=0;p<P;p++){
    for(int i=0;i<N;i++) pop[p].s[i] = (signed char)((xr()&1)?1:-1);
    if(globalBest < (1LL<<61) && p%3==2){
      memcpy(pop[p].s, bestA, N);
      int np = 1 + (int)(xr()%40u);
      for(int i=0;i<np;i++) pop[p].s[xr()%N] = (signed char)((xr()&1)?1:-1);
    }
    computeC(pop[p].s);
    long long E = energyC();
    pop[p].E = ts_search(pop[p].s, E, maxit, stag, tlo, thi, pop[p].s);
    totalLS++;
  }
  long long gens=0;
  while(1){
    double el=(double)(clock()-start)/CLOCKS_PER_SEC;
    if(el>tlim) break;
    /* tournament selection */
    int a1 = (int)(xr()%(unsigned)P), a2=(int)(xr()%(unsigned)P);
    int p1 = (pop[a1].E <= pop[a2].E)?a1:a2;
    int b1 = (int)(xr()%(unsigned)P), b2=(int)(xr()%(unsigned)P);
    int p2 = (pop[b1].E <= pop[b2].E)?b1:b2;
    if(p1==p2) p2 = (int)(xr()%(unsigned)P);
    /* uniform crossover */
    for(int i=0;i<N;i++) tmp[i] = (xr()&1)?pop[p1].s[i]:pop[p2].s[i];
    /* mutation */
    if((xr()%100u) < 30u){ int nm=1+(int)(xr()%3u); for(int i=0;i<nm;i++) tmp[xr()%N] = (signed char)((xr()&1)?1:-1); }
    /* pick worst */
    int w=0; for(int p=1;p<P;p++) if(pop[p].E > pop[w].E) w=p;
    computeC(tmp);
    long long E = energyC();
    long long newE = ts_search(tmp, E, maxit, stag, tlo, thi, tmp);
    totalLS++; gens++;
    if(newE < pop[w].E && hdist(tmp, pop[w].s) > N/8){
      memcpy(pop[w].s, tmp, N); pop[w].E = newE;
    } else if(newE < pop[w].E){
      memcpy(pop[w].s, tmp, N); pop[w].E = newE;
    }
    if((gens % 200)==0){
      /* diversify worst if stagnant */
      int w2=0; for(int p=1;p<P;p++) if(pop[p].E > pop[w2].E) w2=p;
      if(xr()%2u){
        for(int i=0;i<N;i++) pop[w2].s[i] = (signed char)((xr()&1)?1:-1);
      } else {
        memcpy(pop[w2].s, bestA, N);
        int np=2+(int)(xr()%30u);
        for(int i=0;i<np;i++) pop[w2].s[xr()%N] = (signed char)((xr()&1)?1:-1);
      }
      computeC(pop[w2].s);
      long long E2 = energyC();
      pop[w2].E = ts_search(pop[w2].s, E2, maxit, stag, tlo, thi, pop[w2].s);
      totalLS++;
    }
  }
  printf("FINAL best=%lld gens=%lld LS=%lld iters=%lld\n", globalBest, gens, totalLS, totalIt);
  saveBest();
  return 0;
}
