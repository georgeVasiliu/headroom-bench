#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
#define PAD (4*N+16)
#define OFF N

static unsigned long long s0, s1;
static inline unsigned long long rotl(const unsigned long long x, int k){ return (x<<k)|(x>>(64-k)); }
static inline unsigned long long nextr(void){
  const unsigned long long result = s0+s1;
  const unsigned long long t = s1<<17;
  s1 ^= s0; s0 = rotl(s0,49)^t^(t<<21);
  return result;
}
static inline double urand(void){ return (nextr()>>11)*(1.0/9007199254740992.0); }
static void seedrng(unsigned long long s){ s0 = s*0x9E3779B97F4A7C15ULL+1; s1 = (s+12345)*0xD1342543DE82EF95ULL+7; for(int i=0;i<20;i++) nextr(); }

static int b[PAD], C[N], D[N];
static long long E;

/* exp(-x) table, x in [0,20] */
static double exptab[4096];

static void initexp(void){
  for(int i=0;i<4096;i++) exptab[i] = exp(-20.0*i/4095.0);
}
static inline double fexp(double x){
  if(x>=20.0) return 0.0;
  int idx = (int)(x*(4095.0/20.0));
  return exptab[idx];
}

static void recompute(void){
  E = 0;
  for(int k=1;k<N;k++){
    int c=0;
    for(int i=1;i+k<=N;i++) c += b[OFF+i]*b[OFF+i+k];
    C[k]=c;
    E += (long long)c*c;
  }
}

static inline long long deltaFlip(int pos){
  int bi = b[OFF+pos];
  int *p = b+OFF+pos;
  long long dE=0;
  for(int k=1;k<N;k++){
    int d = -2*bi*(p[-k]+p[k]);
    D[k]=d;
    dE += (long long)d*(2*C[k]+d);
  }
  return dE;
}
static inline void applyFlip(int pos, long long dE){
  for(int k=1;k<N;k++) C[k]+=D[k];
  b[OFF+pos] = -b[OFF+pos];
  E += dE;
}

static int bestb[N+1];
static long long bestE = 1LL<<60;
static const char *outfile;

static void saveresult(void){
  char buf[N+2];
  for(int i=1;i<=N;i++) buf[i-1] = b[i]>0?'+':'-';
  buf[N]=0;
  FILE *f=fopen(outfile,"w");
  if(!f) return;
  fprintf(f,"%s\n",buf);
  fclose(f);
  for(int i=1;i<=N;i++) bestb[i]=b[OFF+i];
  bestE=E;
}

static void randomInit(void){
  memset(b,0,sizeof(b));
  for(int i=1;i<=N;i++) b[OFF+i] = (nextr()&1)?1:-1;
}

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):10.0;
  unsigned long long seed = argc>2?strtoull(argv[2],0,10):12345;
  outfile = argc>3?argv[3]:"best.txt";
  double T0 = argc>4?atof(argv[4]):300.0;
  double T1 = argc>5?atof(argv[5]):0.3;
  long runsteps = argc>6?atol(argv[6]):2000000;
  initexp();
  seedrng(seed);
  clock_t start = clock();
  long totalflips=0;
  int runs=0;
  while(1){
    double elapsed = (double)(clock()-start)/CLOCKS_PER_SEC;
    if(elapsed>tlimit) break;
    randomInit();
    recompute();
    runs++;
    if(E<bestE) saveresult();
    double logratio = log(T1/T0);
    for(long st=0; st<runsteps; st++){
      double frac = (double)(st % runsteps)/(double)runsteps;
      double T = T0*exp(logratio*frac);
      int pos = 1 + (int)(nextr()%(unsigned)N);
      long long dE = deltaFlip(pos);
      totalflips++;
      if(dE<=0 || urand() < fexp((double)dE/T)){
        applyFlip(pos,dE);
        if(E<bestE){
          saveresult();
        }
      }
    }
    /* report */
    fprintf(stderr,"run %d bestE=%lld elapsed=%.1f flips=%ld\n",runs,bestE,(double)(clock()-start)/CLOCKS_PER_SEC,totalflips);
  }
  /* final: write best */
  for(int i=1;i<=N;i++) b[OFF+i]=bestb[i];
  E=bestE;
  saveresult();
  printf("BEST %lld  merit %.4f  runs=%d flips=%ld\n",bestE, (double)N*N/(2.0*bestE), runs, totalflips);
  return 0;
}
