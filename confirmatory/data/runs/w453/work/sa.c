#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178

static int a[N];
static int C[N];
static int dcb[N];
static uint64_t rs;
static inline uint64_t rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)((rnd64()>>11)%(uint64_t)n); }

static void compC(void){
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; }
}
static long energy(void){ long e=0; for(int k=1;k<N;k++) e+=(long)C[k]*C[k]; return e; }

static inline int deltaE(int i){
  int ai=a[i]; int dE=0;
  for(int k=1;k<N;k++){
    int s=0; int il=i-k, ir=i+k;
    if(il>=0) s+=a[il];
    if(ir<N) s+=a[ir];
    int d=-2*ai*s;
    dcb[k]=d;
    int nv=C[k]+d;
    dE += nv*nv - C[k]*C[k];
  }
  return dE;
}
static inline void applyFlip(int i){ a[i]=-a[i]; for(int k=1;k<N;k++) C[k]+=dcb[k]; }

static double now(void){
  struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
  return ts.tv_sec + 1e-9*ts.tv_nsec;
}
static int best_a[N]; static long best_E;
static void saveBest(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<N;i++) fputc(best_a[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void loadSeq(const char*fn){
  FILE*f=fopen(fn,"r"); int i=0,c;
  while((c=fgetc(f))!=EOF && i<N){ if(c=='+') a[i++]=1; else if(c=='-') a[i++]=-1; }
  fclose(f); while(i<N) a[i++]=1;
}
/* steepest descent to local optimum */
static long polish(long E){
  for(;;){
    int bi=-1,bd=0;
    for(int i=0;i<N;i++){ int d=deltaE(i); if(d<bd){ bd=d; bi=i; } }
    if(bi<0) break;
    deltaE(bi); applyFlip(bi); E+=bd;
    if(E<best_E){ best_E=E; memcpy(best_a,a,sizeof(a)); }
  }
  return E;
}

int main(int argc,char**argv){
  uint64_t seed=strtoull(argv[1],0,10);
  double T0=atof(argv[2]),T1=atof(argv[3]),tl=atof(argv[4]);
  const char*infile=argv[5]; const char*outfile=argv[6];
  double alpha=atof(argv[7]); int blockMul=atoi(argv[8]); int useBest=atoi(argv[9]);
  rs=seed*0x9E3779B97F4A7C15ULL+0x1234567ULL;
  for(int i=0;i<10;i++) rnd64();
  best_E=1000000000L;
  double tstart=now(); int first=1;
  while(now()-tstart<tl){
    if(first && infile && strcmp(infile,"-")!=0){ loadSeq(infile); }
    else if(useBest && best_E<1000000000L){
      memcpy(a,best_a,sizeof(a));
      int kicks=1+rndn(5);
      for(int t=0;t<kicks;t++){ int p=rndn(N); a[p]=-a[p]; }
    } else { for(int i=0;i<N;i++) a[i]=(rnd64()&1)?1:-1; }
    first=0;
    compC(); long E=energy();
    if(E<best_E){ best_E=E; memcpy(best_a,a,sizeof(a)); }
    double T=T0;
    while(T>T1 && now()-tstart<tl){
      int L=blockMul*N;
      for(int it=0;it<L;it++){
        int i=rndn(N); int dE=deltaE(i);
        if(dE<=0 || ((double)(rnd64()>>11)/9007199254740992.0)<exp(-(double)dE/T)){
          applyFlip(i); E+=dE;
          if(E<best_E){ best_E=E; memcpy(best_a,a,sizeof(a)); }
        }
      }
      T*=alpha;
    }
    polish(E);
  }
  saveBest(outfile);
  printf("seed %llu bestE %ld time %.1f\n",(unsigned long long)seed,best_E,now()-tstart);
  return 0;
}
