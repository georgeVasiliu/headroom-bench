#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#define N 178
static int a[N+2];
static int C[N];
static long long E;
static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0); }
static inline unsigned int rndn(int n){ return (unsigned int)(rnd64()%(unsigned long long)n); }

static int best[N+2];
static long long bestE = (long long)1<<60;
static const char* outfile;

static void initC(void){
  for(int k=1;k<N;k++){ int s=0; for(int i=1;i+k<=N;i++) s+=a[i]*a[i+k]; C[k]=s; }
  E=0; for(int k=1;k<N;k++) E+=(long long)C[k]*C[k];
}
static inline int Kmax(int i){ int K=i-1; if(N-i>K)K=N-i; return K; }

static inline long long deltaE(int i){
  int x=a[i]; int K=Kmax(i); long long d=0;
  for(int k=1;k<=K;k++){
    int t=0;
    if(i-k>=1) t+=a[i-k];
    if(i+k<=N) t+=a[i+k];
    int c=C[k]; int nc=c-2*x*t;
    d += (long long)(nc-c)*(nc+c);
  }
  return d;
}
static inline void doFlip(int i){
  int x=a[i]; int K=Kmax(i);
  for(int k=1;k<=K;k++){
    int t=0;
    if(i-k>=1) t+=a[i-k];
    if(i+k<=N) t+=a[i+k];
    int nc=C[k]-2*x*t; E += (long long)(nc-C[k])*(nc+C[k]); C[k]=nc;
  }
  a[i]=-x;
}

static void saveBest(void){
  if(E<bestE){
    bestE=E; memcpy(best,a,sizeof(a));
    FILE*f=fopen(outfile,"w");
    for(int i=1;i<=N;i++) fputc(a[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
    fprintf(stderr,"new best E=%lld score=%lld\n",bestE,(long long)(15842000000LL/bestE));
    fflush(stderr);
  }
}

/* pair flip (skew-symmetric mode) */
static inline long long deltaPairApply(int i){
  int m=N+1-i;
  long long d1=deltaE(i); doFlip(i);
  long long d2=deltaE(m); doFlip(m);
  return d1+d2;
}
static inline void revertPair(int i){
  int m=N+1-i;
  doFlip(m); doFlip(i);
}

static void descendSingle(void){
  for(;;){
    long long bd=0; int bi=-1;
    for(int i=1;i<=N;i++){ long long d=deltaE(i); if(d<bd){bd=d;bi=i;} }
    if(bi<0) break;
    doFlip(bi);
  }
}
static void descendPair(void){
  for(;;){
    long long bd=0; int bi=-1;
    for(int i=1;i<=N/2;i++){
      int m=N+1-i;
      long long d1=deltaE(i); doFlip(i);
      long long d2=deltaE(m); doFlip(m);
      long long d=d1+d2;
      doFlip(m); doFlip(i);
      if(d<bd){bd=d;bi=i;}
    }
    if(bi<0) break;
    deltaPairApply(bi);
  }
}

static void randomInit(void){ for(int i=1;i<=N;i++) a[i]=(rnd64()&1)?1:-1; }
static void perturbFromBest(int cnt){
  memcpy(a,best,sizeof(a));
  for(int t=0;t<cnt;t++){ int i=1+rndn(N); a[i]=-a[i]; }
}

int main(int argc,char**argv){
  /* args: seed mode totalflips runs T0 T1 outfile */
  unsigned long long seed = strtoull(argv[1],0,10);
  int mode = atoi(argv[2]);
  long long total = atoll(argv[3]);
  int runs = atoi(argv[4]);
  double T0 = atof(argv[5]);
  double T1 = atof(argv[6]);
  outfile = argv[7];
  rs = seed*2654435761ULL + 88172645463325252ULL; if(!rs) rs=1;
  for(int i=0;i<10;i++) rnd64();

  if(mode==0){
    for(int r=0;r<runs;r++){
      if(r%3==2 && bestE<(1LL<<59)) perturbFromBest(8); else randomInit();
      initC();
      long long per = total/runs;
      double T=T0, cool=pow(T1/T0, 1.0/(double)per);
      for(long long s=0;s<per;s++){
        int i=1+rndn(N);
        long long d=deltaE(i);
        if(d<=0 || urand()<exp(-(double)d/T)) doFlip(i);
        T*=cool;
        if((s&0xFFFFF)==0xFFFFF && T<T1*1.5) T=T1*1.5;
      }
      descendSingle();
      saveBest();
    }
  } else {
    for(int r=0;r<runs;r++){
      if(r%3==2 && bestE<(1LL<<59)) perturbFromBest(6); else randomInit();
      /* enforce skew symmetry: a[N+1-i] = (-1)^(i+1) a[i]  -> build from first half */
      for(int i=1;i<=N/2;i++) a[N+1-i] = ((i&1)?-1:1)*a[i];
      initC();
      long long per = total/runs;
      double T=T0, cool=pow(T1/T0, 1.0/(double)per);
      for(long long s=0;s<per;s++){
        int i=1+rndn(N/2);
        long long d=deltaPairApply(i);
        if(!(d<=0 || urand()<exp(-(double)d/T))) revertPair(i);
        T*=cool;
      }
      descendPair();
      saveBest();
    }
  }
  fprintf(stderr,"final best E=%lld\n",bestE);
  return 0;
}
