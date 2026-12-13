#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 178
static int A[N], C[N], dcb[N];
static int dl[N], idx[N];
static double cum[N+1];
static uint64_t rs;
static inline uint64_t rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(void){ return (double)(rnd64()>>11)/9007199254740992.0; }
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
static int cmp(const void*a,const void*b){
  int x=dl[*(const int*)a], y=dl[*(const int*)b];
  return (x>y)-(x<y);
}
int main(int argc,char**argv){
  uint64_t seed=strtoull(argv[1],0,10);
  double tl=atof(argv[2]);
  const char*infile=argv[3]; outf=argv[4];
  double tau=atof(argv[5]);
  int useBest=atoi(argv[6]);
  int kickMax=atoi(argv[7]);
  rs=seed*0x9E3779B97F4A7C15ULL+0x2468ACULL;
  for(int i=0;i<10;i++) rnd64();
  cum[0]=0; for(int r=1;r<=N;r++) cum[r]=cum[r-1]+pow((double)r,-tau);
  for(int r=0;r<=N;r++) cum[r]/=cum[N];
  int startA[N]; int have=0;
  if(infile && strcmp(infile,"-")!=0){
    FILE*f=fopen(infile,"r"); int i=0,c;
    if(f){ while((c=fgetc(f))!=EOF && i<N){ if(c=='+') startA[i++]=1; else if(c=='-') startA[i++]=-1; } fclose(f); have=(i==N); }
  }
  double tstart=now(); int first=1; long steps=0;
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
    long stepsPerRun=(long)(20000);
    for(long st=0; st<stepsPerRun && now()-tstart<tl; st++){
      steps++;
      for(int i=0;i<N;i++){ dl[i]=deltaBit(i); idx[i]=i; }
      qsort(idx,N,sizeof(int),cmp);
      double u=rndd();
      int lo=0,hi=N;
      while(lo<hi-1){ int mid=(lo+hi)/2; if(cum[mid]<=u) lo=mid; else hi=mid; }
      int r=lo; if(r>=N) r=N-1;
      int p=idx[r];
      deltaBit(p); applyBit(p); E+=dl[p];
      if(E<best_E){ best_E=E; memcpy(best_A,A,sizeof(A)); saveBest(); printf("  %.2f E=%ld\n",now()-tstart,E); fflush(stdout); }
    }
  }
  printf("seed %llu bestE %ld steps %ld time %.1f\n",(unsigned long long)seed,best_E,steps,now()-tstart);
  return 0;
}
