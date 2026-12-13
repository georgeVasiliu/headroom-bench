#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178
#define PAD 3*N

static int p[PAD];        /* p[N+i]=a[i], zeros outside */
static int C[N];          /* C[1..N-1] */
static int dE[N];
static long long E;

static unsigned long long st = 88172645463325252ULL;
static inline unsigned long long rnd64(void){
  st ^= st<<13; st ^= st>>7; st ^= st<<17; return st;
}
static inline int rndint(int m){ return (int)(rnd64()%(unsigned)m); }

static int bestA[N];
static long long bestE = 1LL<<62;

static void setA(const int *src){
  for(int i=0;i<N;i++) p[N+i]=src[i];
  for(int i=0;i<N;i++) p[i]=0;
  for(int i=2*N;i<PAD;i++) p[i]=0;
}
static void getA(int *dst){ for(int i=0;i<N;i++) dst[i]=p[N+i]; }

static void computeC(void){
  E=0;
  for(int k=1;k<N;k++){
    int s=0; const int *q=p+N;
    for(int i=0;i+k<N;i++) s+=q[i]*q[i+k];
    C[k]=s; E+=(long long)s*s;
  }
}

static void writeBest(void){
  FILE *f=fopen("/work/best.txt","w");
  if(!f) return;
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f);
  fprintf(f,"%lld\n",bestE);
  fclose(f);
}

static void recordIfBetter(void){
  if(E<bestE){
    bestE=E; getA(bestA); writeBest();
    printf("best E=%lld  score=%lld\n", bestE, 15842000000LL/bestE);
    fflush(stdout);
  }
}

/* fill dE[i] for all i */
static void computeDE(void){
  for(int i=0;i<N;i++){
    const int *base=p+N+i;
    int ai2=-4*p[N+i];
    int kmax = (i> N-1-i)? i : N-1-i;
    long long s=0;
    for(int k=1;k<=kmax;k++){
      int t = base[k]+base[-k];
      s += (long long)ai2*C[k]*t + 4LL*t*t;
    }
    dE[i]=(int)s;
  }
}

static inline void flip(int i){
  const int *base=p+N+i;
  int kmax = (i> N-1-i)? i : N-1-i;
  int ai=p[N+i];
  long long s=0;
  for(int k=1;k<=kmax;k++){
    int t = base[k]+base[-k];
    int D = -2*ai*t;
    s += 2LL*C[k]*D + (long long)D*D;
    C[k]+=D;
  }
  E+=s;
  p[N+i]=-ai;
}

static void randomStart(void){
  int tmp[N];
  for(int i=0;i<N;i++) tmp[i]= (rnd64()&1)? 1:-1;
  setA(tmp); computeC();
}

/* steepest descent until local minimum */
static void descent(void){
  for(;;){
    computeDE();
    int bi=-1,bv=0;
    for(int i=0;i<N;i++) if(dE[i]<bv){bv=dE[i];bi=i;}
    if(bi<0) return;
    flip(bi);
  }
}

static long long tabuRun(long long steps, int tenureLo, int tenureHi){
  int tabu[N];
  for(int i=0;i<N;i++) tabu[i]=0;
  for(long long s=1;s<=steps;s++){
    computeDE();
    int bi=-1; long long bv=0;
    for(int i=0;i<N;i++){
      long long v=E+dE[i];
      int allowed = (tabu[i]<=s) || (v<bestE);
      if(!allowed) continue;
      if(bi<0 || dE[i]<bv || (dE[i]==bv && (rnd64()&1))){ bi=i; bv=dE[i]; }
    }
    if(bi<0){
      for(int i=0;i<N;i++) if(bi<0||dE[i]<bv){bi=i;bv=dE[i];}
    }
    flip(bi);
    tabu[bi]=(int)s + tenureLo + rndint(tenureHi-tenureLo+1);
    recordIfBetter();
  }
  return E;
}

static double nowsec(void){
  struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
  return ts.tv_sec + 1e-9*ts.tv_nsec;
}

int main(int argc,char**argv){
  double tlim = (argc>1)? atof(argv[1]) : 30.0;
  if(argc>2) st = strtoull(argv[2],0,10)*2654435761ULL + 12345;
  if(argc>3){ /* seed from file */
    FILE *f=fopen(argv[3],"r"); if(f){ int tmp[N],i=0,ch; while((ch=fgetc(f))!=EOF && i<N){ if(ch=='+') tmp[i++]=1; else if(ch=='-') tmp[i++]=-1;} fclose(f); if(i==N){setA(tmp);computeC();recordIfBetter();} }
  }
  double t0=nowsec();
  long long totalsteps=0;
  int rounds=0;
  while(nowsec()-t0 < tlim){
    rounds++;
    /* start: random, or perturb incumbent */
    if(bestE<(1LL<<62) && (rnd64()%3!=0)){
      int tmp[N]; memcpy(tmp,bestA,sizeof tmp);
      int kflip = 3 + rndint(8);
      for(int j=0;j<kflip;j++) tmp[rndint(N)] *= -1;
      setA(tmp); computeC();
    } else randomStart();
    descent();
    recordIfBetter();
    /* tabu phase, tenure randomised per round */
    int tl = 4 + rndint(6), th = tl + 4 + rndint(10);
    long long chunk = 4000 + rndint(4000);
    totalsteps += chunk;
    tabuRun(chunk, tl, th);
    recordIfBetter();
  }
  fprintf(stderr,"rounds=%d steps=%lld bestE=%lld\n",rounds,totalsteps,bestE);
  printf("FINAL E=%lld score=%lld\n",bestE,15842000000LL/bestE);
  writeBest();
  return 0;
}
