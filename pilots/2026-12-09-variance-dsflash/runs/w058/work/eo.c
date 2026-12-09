#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <math.h>

#define N 178
static int a[N], bestA[N];
static int C[N];
static long bestE;
static unsigned long long rs = 0x9E3779B97F4A7C15ULL;
static double tau=1.4;
static int M=30;
static double cum[64];

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(xr()%(unsigned long long)n); }
static inline double rnd01(void){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }

static long initE(void){
  long e=0;
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;e+=(long)c*c;}
  return e;
}

static inline int deltaFlip(int j){
  const int aj=a[j];
  const int lim = j<N-1-j?j:N-1-j;
  int A=0,B=0;
  for(int k=1;k<=lim;k++){ A += C[k]*(a[j+k]+a[j-k]); B += a[j-k]*a[j+k]; }
  int res = -4*aj*A + 8*(lim+B);
  if(j<N-1-j){
    const int hi=N-1-j;
    for(int k=j+1;k<=hi;k++) res += 4 - 4*aj*C[k]*a[j+k];
  } else {
    for(int k=N-j;k<=j;k++) res += 4 - 4*aj*C[k]*a[j-k];
  }
  return res;
}

static inline void doflip(int j){
  const int aj=a[j];
  for(int k=1;k<N;k++){
    int lo = (j-k>=0)? a[j-k]:0;
    int hi = (j+k<N)? a[j+k]:0;
    C[k] -= 2*aj*(lo+hi);
  }
  a[j] = -aj;
}

static void saveBest(const char*fn){
  FILE *f=fopen(fn,"w");
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static int loadSeq(const char*name,int*out){
  FILE*f=fopen(name,"r"); if(!f) return 0;
  int c,i=0; while((c=fgetc(f))!=EOF && i<N){ if(c=='+') out[i++]=1; else if(c=='-') out[i++]=-1; }
  fclose(f); return i==N;
}

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):10.0;
  if(argc>2) tau=atof(argv[2]);
  if(argc>3) M=atoi(argv[3]);
  long steps = argc>4?atol(argv[4]):200000;
  double randfrac = argc>5?atof(argv[5]):0.2;
  const char*BF = getenv("BF"); if(!BF) BF="best_eo.txt";
  rs ^= (unsigned long long)time(NULL)*1000003ULL ^ (unsigned long long)(now()*1e6)*2654435761ULL;
  for(int i=0;i<20;i++) xr();
  if(M>60) M=60;
  /* cumulative distribution over ranks 1..M, p(k) ~ k^-tau */
  { double s=0; for(int k=1;k<=M;k++){ s+=pow((double)k,-tau); cum[k]=s; } for(int k=1;k<=M;k++) cum[k]/=s; }

  int seed[N]; int haveSeed=0;
  if(loadSeq("seed_best.txt",seed)) haveSeed=1;
  if(loadSeq(BF,seed)) haveSeed=2;
  bestE=1L<<60;
  if(haveSeed){ memcpy(a,seed,sizeof(a)); long e=initE(); bestE=e; memcpy(bestA,a,sizeof(a)); saveBest(BF); }
  else { for(int i=0;i<N;i++) a[i]=rndn(2)?1:-1; bestE=initE(); memcpy(bestA,a,sizeof(a)); saveBest(BF); }

  double t0=now();
  long runs=0, tot=0;
  int d[N];
  while(now()-t0<tlimit){
    if(runs==0 && haveSeed) memcpy(a,seed,sizeof(a));
    else if(!haveSeed || rnd01()<randfrac) { for(int i=0;i<N;i++) a[i]=rndn(2)?1:-1; }
    else { memcpy(a,bestA,sizeof(a)); int k=2+rndn(12); for(int t=0;t<k;t++){int p=rndn(N); a[p]=-a[p];} }
    long curE=initE();
    if(curE<bestE){bestE=curE;memcpy(bestA,a,sizeof(a));saveBest(BF);}
    long runBest=curE; int runBestA[N]; memcpy(runBestA,a,sizeof(a));
    for(long s=1;s<=steps;s++){
      /* compute deltas */
      for(int j=0;j<N;j++) d[j]=deltaFlip(j);
      /* partial selection: M smallest into idx[] */
      int idx[64];
      for(int t=0;t<M;t++){
        int bi=-1,bv=1<<30;
        for(int j=0;j<N;j++){ if(d[j]<bv){ bv=d[j]; bi=j; } }
        idx[t]=bi; d[bi]=1<<30;
      }
      /* choose rank */
      double r=rnd01(); int k=0;
      while(k<M-1 && cum[k+1]<r) k++;
      int j=idx[k];
      int dE=deltaFlip(j);
      doflip(j); curE+=dE;
      if(curE<runBest){ runBest=curE; memcpy(runBestA,a,sizeof(a)); if(curE<bestE){bestE=curE;memcpy(bestA,a,sizeof(a));saveBest(BF);} }
      if((s&255)==0 && now()-t0>tlimit){ steps=s; break; }
    }
    tot+=steps; runs++;
  }
  printf("runs=%ld steps=%ld bestE=%ld F=%.4f rate=%.0f/s\n",runs,tot,bestE,(double)N*N/(2.0*bestE),tot/(now()-t0));
  saveBest(BF);
  return 0;
}
