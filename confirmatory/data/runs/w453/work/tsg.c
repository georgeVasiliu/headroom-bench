#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#ifndef NN
#define NN 178
#endif
#define N NN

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
static const char* outf;
static void saveBest(void){
  FILE*f=fopen(outf,"w");
  for(int i=0;i<N;i++) fputc(best_a[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void loadSeq(const char*fn){
  FILE*f=fopen(fn,"r"); int i=0,c;
  while((c=fgetc(f))!=EOF && i<N){ if(c=='+') a[i++]=1; else if(c=='-') a[i++]=-1; }
  fclose(f); while(i<N) a[i++]=1;
}

/* partial-neighborhood tabu search */
int main(int argc,char**argv){
  uint64_t seed=strtoull(argv[1],0,10);
  double tl=atof(argv[2]);
  const char*infile=argv[3]; outf=argv[4];
  int tmin=atoi(argv[5]), tmax=atoi(argv[6]);
  int stagMul=atoi(argv[7]);   /* restart after stagMul*N non-improving iters */
  int useBest=atoi(argv[8]);
  int m=atoi(argv[9]);         /* neighbourhood sample size */
  rs=seed*0x9E3779B97F4A7C15ULL+0x7654321ULL;
  for(int i=0;i<10;i++) rnd64();
  best_E=1000000000L;
  double tstart=now(); int first=1;
  int tabu[N]; memset(tabu,0,sizeof(tabu));
  long totiter=0;
  while(now()-tstart<tl){
    if(first && infile && strcmp(infile,"-")!=0){ loadSeq(infile); }
    else if(useBest && best_E<1000000000L){
      memcpy(a,best_a,sizeof(a));
      int kicks=1+rndn(5);
      for(int t=0;t<kicks;t++){ int p=rndn(N); a[p]=-a[p]; }
    } else { for(int i=0;i<N;i++) a[i]=(rnd64()&1)?1:-1; }
    first=0;
    compC(); long E=energy();
    if(E<best_E){ best_E=E; memcpy(best_a,a,sizeof(a)); saveBest(); }
    memset(tabu,0,sizeof(tabu));
    long lastImp=0; long iter=0;
    long staglim=(long)stagMul*N;
    while(iter-lastImp < staglim && now()-tstart<tl){
      iter++; totiter++;
      int bi=-1; int bd=1<<30;
      if(m>=N){
        for(int i=0;i<N;i++){
          int d=deltaE(i);
          if(tabu[i]>0 && !(E+d<best_E)) continue;
          if(d<bd){ bd=d; bi=i; }
        }
      } else {
        for(int t=0;t<m;t++){
          int i=rndn(N);
          int d=deltaE(i);
          if(tabu[i]>0 && !(E+d<best_E)) continue;
          if(d<bd){ bd=d; bi=i; }
        }
      }
      if(bi<0){ for(int i=0;i<N;i++){ int d=deltaE(i); if(d<bd){ bd=d; bi=i; } } }
      deltaE(bi); applyFlip(bi); E+=bd;
      tabu[bi]= tmin + rndn(tmax-tmin+1);
      for(int i=0;i<N;i++) if(tabu[i]>0) tabu[i]--;
      if(E<best_E){ best_E=E; memcpy(best_a,a,sizeof(a)); saveBest(); lastImp=iter; printf("  %.1f E=%ld\n",now()-tstart,E); fflush(stdout); }
    }
  }
  printf("seed %llu bestE %ld iters %ld time %.1f\n",(unsigned long long)seed,best_E,totiter,now()-tstart);
  return 0;
}
