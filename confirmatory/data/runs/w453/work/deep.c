#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
static int A[N], C[N], dcb[N];
static uint64_t rs;
static inline uint64_t rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)((rnd64()>>11)%(uint64_t)n); }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void compC(void){ for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=A[i]*A[i+k]; C[k]=c; } }
static long energy(void){ long e=0; for(int k=1;k<N;k++) e+=(long)C[k]*C[k]; return e; }

static int best_A[N]; static long best_E=1000000000L; static const char*outf;
static void saveBest(void){
  FILE*f=fopen(outf,"w");
  for(int i=0;i<N;i++) fputc(best_A[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static inline int deltaBit(int i){
  int ai=A[i],dE=0;
  for(int k=1;k<N;k++){
    int s=0;
    if(i-k>=0) s+=A[i-k];
    if(i+k<N) s+=A[i+k];
    int d=-2*ai*s; dcb[k]=d;
    int nv=C[k]+d; dE+=nv*nv-C[k]*C[k];
  }
  return dE;
}
static inline void applyBit(int i){ A[i]=-A[i]; for(int k=1;k<N;k++) C[k]+=dcb[k]; }

static inline int deltaPair(int p,int q){
  int ap=A[p],aq=A[q],dE=0;
  int w=q-p;
  for(int k=1;k<N;k++){
    int s1=0;
    if(p-k>=0) s1+=A[p-k];
    if(p+k<N) s1+=A[p+k];
    int s2=0;
    if(q-k>=0) s2+=A[q-k];
    if(q+k<N) s2+=A[q+k];
    int d=-2*(ap*s1+aq*s2);
    if(k==w) d+=4*ap*aq;
    dcb[k]=d;
    int nv=C[k]+d; dE+=nv*nv-C[k]*C[k];
  }
  return dE;
}
static inline void applyPair(int p,int q){ A[p]=-A[p]; A[q]=-A[q]; for(int k=1;k<N;k++) C[k]+=dcb[k]; }

/* steepest descent over single flips */
static long desc1(long E){
  for(;;){
    int bi=-1,bd=0;
    for(int i=0;i<N;i++){ int d=deltaBit(i); if(d<bd){ bd=d; bi=i; } }
    if(bi<0) break;
    deltaBit(bi); applyBit(bi); E+=bd;
    if(E<best_E){ best_E=E; memcpy(best_A,A,sizeof(A)); saveBest(); }
  }
  return E;
}

int main(int argc,char**argv){
  uint64_t seed=strtoull(argv[1],0,10);
  double tl=atof(argv[2]);
  const char*infile=argv[3]; outf=argv[4];
  long pairTrials=atol(argv[5]);   /* random pair trials before perturbing */
  int kickMax=atoi(argv[6]);
  int useBest=atoi(argv[7]);
  rs=seed*0x9E3779B97F4A7C15ULL+0x13579BULL;
  for(int i=0;i<10;i++) rnd64();
  int startA[N]; int have=0;
  if(infile && strcmp(infile,"-")!=0){
    FILE*f=fopen(infile,"r"); int i=0,c;
    if(f){ while((c=fgetc(f))!=EOF && i<N){ if(c=='+') startA[i++]=1; else if(c=='-') startA[i++]=-1; } fclose(f); have=(i==N); }
  }
  double tstart=now();
  int first=1;
  long total=0;
  while(now()-tstart<tl){
    if(first && have){ memcpy(A,startA,sizeof(A)); }
    else if(useBest && best_E<1000000000L){
      memcpy(A,best_A,sizeof(A));
      int kicks=1+rndn(kickMax);
      for(int t=0;t<kicks;t++){ int p=rndn(N); A[p]=-A[p]; }
    } else { for(int i=0;i<N;i++) A[i]=(rnd64()&1)?1:-1; }
    first=0;
    compC(); long E=energy();
    if(E<best_E){ best_E=E; memcpy(best_A,A,sizeof(A)); saveBest(); }
    E=desc1(E);
    /* alternate: random pair trials, accepting improving pairs (first improvement) */
    for(;;){
      int improved=0;
      for(long t=0;t<pairTrials;t++){
        int p=rndn(N), q=rndn(N); if(p==q) continue;
        if(p>q){ int tmp=p;p=q;q=tmp; }
        int d=deltaPair(p,q);
        if(d<0){
          applyPair(p,q); E+=d; total++;
          if(E<best_E){ best_E=E; memcpy(best_A,A,sizeof(A)); saveBest(); printf("  %.2f E=%ld\n",now()-tstart,E); fflush(stdout); }
          improved=1; break;
        }
      }
      if(!improved) break;
      E=desc1(E);
      if(now()-tstart>=tl) break;
    }
    if(now()-tstart>=tl) break;
  }
  printf("seed %llu bestE %ld moves %ld time %.1f\n",(unsigned long long)seed,best_E,total,now()-tstart);
  return 0;
}
