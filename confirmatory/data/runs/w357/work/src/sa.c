#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>

#define N 178

static unsigned long long s[4];
static inline unsigned long long rotl(unsigned long long x,int k){return (x<<k)|(x>>(64-k));}
static inline unsigned long long nextrand(void){
  const unsigned long long result = rotl(s[1]*5,7)*9;
  const unsigned long long t = s[1]<<17;
  s[2]^=s[0]; s[3]^=s[1]; s[1]^=s[2]; s[0]^=s[3]; s[2]^=t; s[3]=rotl(s[3],45);
  return result;
}
static inline double urand(void){ return (double)(nextrand()>>11)*(1.0/9007199254740992.0); }
static inline int irand(int m){ return (int)((nextrand()>>33)%(unsigned long long)m); }

static int a[N+1];        /* 1..N */
static int C[N];          /* C[k], k=1..N-1 */
static long long E;
static int best_a[N+1];
static long long bestE = (long long)1<<62;
static const char *outf;

static double now(void){
  struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
  return ts.tv_sec + 1e-9*ts.tv_nsec;
}

static void compute(void){
  long long e=0;
  for(int k=1;k<N;k++){
    int c=0;
    for(int i=1;i+k<=N;i++) c += a[i]*a[i+k];
    C[k]=c; e += (long long)c*c;
  }
  E=e;
}

static void savebest(void){
  FILE*f=fopen(outf,"w");
  for(int i=1;i<=N;i++) fputc(best_a[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
}

/* full delta of E for flipping position j, returns dE and fills dc[] */
static inline long long dE_of(int j,int *dc){
  int aj=a[j];
  long long dE=0;
  int kmax = (j-1>N-j)?(j-1):(N-j);
  for(int k=1;k<=kmax;k++){
    int s2=0;
    if(j+k<=N) s2 += a[j+k];
    if(j-k>=1) s2 += a[j-k];
    int d = -2*aj*s2;
    dc[k]=d;
    dE += 2*(long long)C[k]*d + (long long)d*d;
  }
  return dE;
}

static inline void apply(int j,int *dc){
  int aj=a[j];
  int kmax = (j-1>N-j)?(j-1):(N-j);
  for(int k=1;k<=kmax;k++){ C[k]+=dc[k]; }
  a[j]=-aj;
  E += 0; /* E updated by caller */
}

/* greedy descent: best-improvement over all single flips; returns final E */
static long long descend(void){
  int dc[N];
  for(;;){
    long long bd=0; int bj=-1; int bdc[N];
    for(int j=1;j<=N;j++){
      long long d=dE_of(j,dc);
      if(d<bd){ bd=d; bj=j; memcpy(bdc,dc,sizeof(int)*N); }
    }
    if(bj<0) break;
    apply(bj,bdc);
    E+=bd;
  }
  return E;
}

int main(int argc,char**argv){
  double T0=atof(argv[1]), T1=atof(argv[2]);
  double secs=atof(argv[3]);
  unsigned long long seed=strtoull(argv[4],0,10);
  outf=argv[5];
  double pert= argc>6? atof(argv[6]) : 0.15;

  s[0]=seed*0x9E3779B97F4A7C15ULL+1; s[1]=s[0]^0x1234567ULL; s[2]=s[0]*3+7; s[3]=s[0]^0xABCDEFULL;
  for(int i=0;i<50;i++) nextrand();

  double tstart=now();
  long long totalsteps=0;

  while(1){
    if(now()-tstart > secs) break;
    /* init: random, or perturb best */
    if(bestE==((long long)1<<62) || urand()<0.35){
      for(int i=1;i<=N;i++) a[i] = (nextrand()&1)?1:-1;
    } else {
      memcpy(a,best_a,sizeof(int)*(N+1));
      int flips = 1 + irand((int)(pert*N)+1);
      for(int t=0;t<flips;t++){ int j=1+irand(N); a[j]=-a[j]; }
    }
    compute();
    double T=T0;
    int dc[N];
    /* anneal */
    long long steps=0;
    double cool = 0.9995;
    while(T>T1){
      for(int inner=0; inner<64; inner++){
        int j=1+irand(N);
        long long d=dE_of(j,dc);
        if(d<=0 || urand() < exp(-(double)d/T)){
          apply(j,dc); E+=d;
        }
      }
      steps+=64;
      T*=cool;
      if((steps&8191)==0 && now()-tstart>secs) break;
    }
    totalsteps+=steps;
    descend();
    if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof(int)*(N+1)); savebest();
      fprintf(stderr,"E=%lld  (F=%.4f) score=%lld  t=%.1f\n", bestE, (double)N*N/(2.0*bestE), 15842000000LL/bestE, now()-tstart);
    }
  }
  fprintf(stderr,"total steps %lld\n", totalsteps);
  return 0;
}
