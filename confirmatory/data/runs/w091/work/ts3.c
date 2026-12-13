#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <immintrin.h>

#define N 178
#define OFF 200
#define NV 12
static short buf[720];
static int C[N+2], a[N+2];
static int dlt[N+2];
static int bestA[N+2];
static long long bestE;

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void buildBuf(void){ for(int i=0;i<720;i++) buf[i]=0; for(int i=1;i<=N;i++) buf[OFF+i]=(short)a[i]; }
static void computeC(void){ for(int k=1;k<N;k++){ int s=0; for(int i=1;i<=N-k;i++) s+=a[i]*a[i+k]; C[k]=s; } }
static long long energy(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }

static void computeDeltasScalar(void){
  for(int j=1;j<=N;j++){
    int aj=a[j]; long long t=0;
    for(int k=1;k<N;k++){
      int s=0; int p=j-k; if(p>=1) s+=a[p]; p=j+k; if(p<=N) s+=a[p];
      if(s) t += (long long)s*((long long)s-(long long)aj*C[k]);
    }
    dlt[j]=(int)(4*t);
  }
}

static inline void computeDeltas(void){
  static short SD[192], SS[192];
  for(int v=0;v<NV;v++){
    __m256i d1=_mm256_setzero_si256(), d2=_mm256_setzero_si256();
    __m256i s1=_mm256_setzero_si256(), s2=_mm256_setzero_si256();
    const short*plo=buf+OFF+1+16*v;
    for(int k=1;k<N;k++){
      __m256i lo=_mm256_loadu_si256((const __m256i*)(plo-k));
      __m256i hi=_mm256_loadu_si256((const __m256i*)(plo+k));
      __m256i s=_mm256_add_epi16(lo,hi);
      __m256i ck=_mm256_set1_epi16((short)C[k]);
      if(k&1){ d1=_mm256_add_epi16(d1,_mm256_mullo_epi16(ck,s)); s1=_mm256_add_epi16(s1,_mm256_mullo_epi16(s,s)); }
      else   { d2=_mm256_add_epi16(d2,_mm256_mullo_epi16(ck,s)); s2=_mm256_add_epi16(s2,_mm256_mullo_epi16(s,s)); }
    }
    __m256i dd=_mm256_add_epi16(d1,d2), ss=_mm256_add_epi16(s1,s2);
    _mm256_storeu_si256((__m256i*)(SD+16*v),dd);
    _mm256_storeu_si256((__m256i*)(SS+16*v),ss);
  }
  for(int j=1;j<=N;j++) dlt[j]=4*(SS[j-1]-a[j]*SD[j-1]);
}

static inline void applyFlip(int j){
  int aj=a[j];
  for(int k=1;k<N;k++){
    int s=0; int p=j-k; if(p>=1) s+=a[p]; p=j+k; if(p<=N) s+=a[p];
    C[k] += -2*aj*s;
  }
  a[j]=-aj; buf[OFF+j]=(short)a[j];
}

static void saveBest(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=1;i<=N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static int sumAbsC(void){ int s=0; for(int k=1;k<N;k++) s+=abs(C[k]); return s; }

int main(int argc,char**argv){
  double tlim=(argc>1)?atof(argv[1]):10.0;
  unsigned seed=(argc>2)?(unsigned)atoi(argv[2]):12345u;
  int tmin=(argc>3)?atoi(argv[3]):8;
  int tmax=(argc>4)?atoi(argv[4]):18;
  long long maxIter=(argc>5)?atoll(argv[5]):3000000LL;
  int stallLim=(argc>6)?atoi(argv[6]):300000;
  int check=(argc>7)?atoi(argv[7]):0;
  srand(seed);
  double t0=now();
  bestE=1LL<<60;
  long long iters=0; int runs=0; int randInit=1;
  if(check){
    for(int i=1;i<=N;i++) a[i]=(rand()&1)?1:-1;
    buildBuf(); computeC();
    for(int step=0;step<20000;step++){
      computeDeltas(); computeDeltasScalar2:;
      /* compare with scalar */
      for(int j=1;j<=N;j++){
        int aj=a[j]; long long t=0;
        for(int k=1;k<N;k++){ int s=0; int p=j-k; if(p>=1)s+=a[p]; p=j+k; if(p<=N)s+=a[p]; if(s) t+=(long long)s*((long long)s-(long long)aj*C[k]); }
        if((int)(4*t)!=dlt[j]){ printf("MISMATCH step=%d j=%d simd=%d sc=%lld\n",step,j,dlt[j],4*t); return 1; }
      }
      int bj=1; for(int j=2;j<=N;j++) if(dlt[j]<dlt[bj]) bj=j;
      int d=dlt[bj]; applyFlip(bj);
      (void)d;
    }
    printf("CHECK OK\n"); return 0;
  }
  while(now()-t0<tlim){
    if(randInit){ for(int i=1;i<=N;i++) a[i]=(rand()&1)?1:-1; }
    else {
      for(int i=1;i<=N;i++) a[i]=bestA[i];
      int q=2+rand()%12;
      for(int t=0;t<q;t++){ int j=1+rand()%N; a[j]=-a[j]; }
    }
    buildBuf(); computeC();
    long long E=energy();
    static int tabu[N+2]; memset(tabu,0,sizeof tabu);
    long long lastImp=0;
    for(long long it=1; it<=maxIter; it++){
      iters++;
      if(sumAbsC() < 16000) computeDeltas(); else computeDeltasScalar();
      int bj=-1, bd=0x7fffffff;
      for(int j=1;j<=N;j++){
        int d=dlt[j];
        if(tabu[j]>it && E+d>=bestE) continue;
        if(d<bd || (d==bd && (rand()&1))){ bd=d; bj=j; }
      }
      if(bj<0){ bj=1+rand()%N; bd=dlt[bj]; }
      applyFlip(bj);
      E+=bd;
      tabu[bj]=it+tmin+rand()%(tmax-tmin+1);
      if(E<bestE){
        bestE=E; memcpy(bestA,a,sizeof a); saveBest();
        printf("E=%lld run=%d it=%lld t=%.2f\n",bestE,runs,iters,now()-t0); fflush(stdout);
        lastImp=it;
      }
      if(it-lastImp>stallLim) break;
      if((it&255)==0 && now()-t0>=tlim) break;
    }
    runs++;
    if(runs>=3) randInit=0;
  }
  printf("FINAL bestE=%lld iters=%lld runs=%d\n",bestE,iters,runs);
  return 0;
}
