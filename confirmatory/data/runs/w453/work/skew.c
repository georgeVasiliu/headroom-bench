#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
#define M 90

static int A[N], C[N], dcb[N], h[M];
static uint64_t rs;
static inline uint64_t rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)((rnd64()>>11)%(uint64_t)n); }

static void build(void){
  for(int i=0;i<89;i++) A[i]=h[i];
  for(int i=1;i<=89;i++) A[177-i]=((i&1)?1:-1)*h[i-1];
  A[177]=h[89];
}
static void compC(void){
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=A[i]*A[i+k]; C[k]=c; }
}
static long energy(void){ long e=0; for(int k=1;k<N;k++) e+=(long)C[k]*C[k]; return e; }

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static int best_A[N]; static long best_E=1000000000L; static const char*outf;
static void saveBest(void){
  FILE*f=fopen(outf,"w");
  for(int i=0;i<N;i++) fputc(best_A[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
/* delta for flipping variable j of the 90-dim subspace */
static inline int deltaVar(int j){
  int p,q;
  if(j<88){ p=j; q=176-j; }
  else if(j==88){ p=88; q=-1; }
  else { p=177; q=-1; }
  int ap=A[p]; int aq=(q>=0)?A[q]:0;
  int dE=0;
  for(int k=1;k<N;k++){
    int s=0;
    if(p-k>=0) s+=A[p-k];
    if(p+k<N) s+=A[p+k];
    s*=ap;
    if(q>=0){
      int t=0;
      if(q-k>=0) t+=A[q-k];
      if(q+k<N) t+=A[q+k];
      s+=aq*t;
    }
    int d=-2*s;
    if(q>=0 && k==q-p) d+=4*ap*aq;
    dcb[k]=d;
    int nv=C[k]+d;
    dE+=nv*nv-C[k]*C[k];
  }
  return dE;
}
static inline void applyVar(int j){
  if(j<88){ A[j]=-A[j]; A[176-j]=-A[176-j]; }
  else if(j==88){ A[88]=-A[88]; }
  else { A[177]=-A[177]; }
  for(int k=1;k<N;k++) C[k]+=dcb[k];
}
/* full single-bit delta */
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

/* steepest descent on full 178 bits */
static long polish(long E){
  for(;;){
    int bi=-1,bd=0;
    for(int i=0;i<N;i++){ int d=deltaBit(i); if(d<bd){ bd=d; bi=i; } }
    if(bi<0) break;
    deltaBit(bi); applyBit(bi); E+=bd;
  }
  if(E<best_E){ best_E=E; memcpy(best_A,A,sizeof(A)); saveBest(); }
  return E;
}

int main(int argc,char**argv){
  uint64_t seed=strtoull(argv[1],0,10);
  double tl=atof(argv[2]);
  const char*infile=argv[3]; outf=argv[4];
  int tmin=atoi(argv[5]),tmax=atoi(argv[6]);
  int stagMul=atoi(argv[7]);
  int useBest=atoi(argv[8]);
  int kickMax=atoi(argv[9]);
  rs=seed*0x9E3779B97F4A7C15ULL+0xABCDEFULL;
  for(int i=0;i<10;i++) rnd64();
  double tstart=now(); int first=1;
  int tabu[M]; memset(tabu,0,sizeof(tabu));
  long totiter=0;
  /* optional load: full 178-bit sequence -> convert to h */
  int loadA[N]; int haveload=0;
  if(infile && strcmp(infile,"-")!=0){
    FILE*f=fopen(infile,"r"); int i=0,c;
    if(f){ while((c=fgetc(f))!=EOF && i<N){ if(c=='+') loadA[i++]=1; else if(c=='-') loadA[i++]=-1; } fclose(f); haveload=(i==N); }
  }
  while(now()-tstart<tl){
    if(first && haveload){
      for(int i=0;i<N;i++) A[i]=loadA[i];
      for(int i=0;i<89;i++) h[i]=A[i];
      h[89]=A[177];
    } else if(useBest && best_E<1000000000L){
      for(int i=0;i<N;i++) A[i]=best_A[i];
      for(int i=0;i<89;i++) h[i]=A[i];
      h[89]=A[177];
      int kicks=1+rndn(kickMax);
      for(int t=0;t<kicks;t++) h[rndn(M)]=-h[rndn(M)];
    } else {
      for(int i=0;i<M;i++) h[i]=(rnd64()&1)?1:-1;
    }
    first=0;
    build(); compC(); long E=energy();
    if(E<best_E){ best_E=E; memcpy(best_A,A,sizeof(A)); saveBest(); }
    memset(tabu,0,sizeof(tabu));
    long lastImp=0, iter=0, staglim=(long)stagMul*M;
    while(iter-lastImp<staglim && now()-tstart<tl){
      iter++; totiter++;
      int bi=-1,bd=1<<30;
      for(int j=0;j<M;j++){
        int d=deltaVar(j);
        if(tabu[j]>0 && !(E+d<best_E)) continue;
        if(d<bd){ bd=d; bi=j; }
      }
      if(bi<0){ for(int j=0;j<M;j++){ int d=deltaVar(j); if(d<bd){ bd=d; bi=j; } } }
      deltaVar(bi); applyVar(bi); E+=bd;
      tabu[bi]=tmin+rndn(tmax-tmin+1);
      for(int j=0;j<M;j++) if(tabu[j]>0) tabu[j]--;
      if(E<best_E){
        int saveA[N]; int saveC[N];
        memcpy(saveA,A,sizeof(A)); memcpy(saveC,C,sizeof(C));
        long E2=polish(E);
        if(E2<best_E){ best_E=E2; memcpy(best_A,A,sizeof(A)); saveBest(); }
        memcpy(A,saveA,sizeof(A)); memcpy(C,saveC,sizeof(C));
        lastImp=iter;
        printf("  %.2f E=%ld it=%ld\n",now()-tstart,E,iter); fflush(stdout);
      }
    }
  }
  printf("seed %llu bestE %ld iters %ld time %.1f\n",(unsigned long long)seed,best_E,totiter,now()-tstart);
  return 0;
}
