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
static int d1[N+2];
static int R[N+2], Conv[2*N+4];
static int curA[N+2], bestA[N+2];
static long long bestE;
static long long g_evals2=0;

static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }
static void buildBuf(void){ memset(buf,0,sizeof buf); for(int i=1;i<=N;i++) buf[OFF+i]=(short)a[i]; }
static void computeC(void){ for(int k=1;k<N;k++){ int s=0; for(int i=1;i<=N-k;i++) s+=a[i]*a[i+k]; C[k]=s; } }
static long long energy(void){ long long e=0; for(int k=1;k<N;k++) e+=(long long)C[k]*C[k]; return e; }
static int deltaOne(int j){ int aj=a[j]; int t=0;
  for(int k=1;k<N;k++){ int s=0; int p=j-k; if(p>=1)s+=a[p]; p=j+k; if(p<=N)s+=a[p]; if(s)t+=s*(s-aj*C[k]); } return 4*t; }
static void computeDeltasScalar(void){ for(int j=1;j<=N;j++) d1[j]=deltaOne(j); }
static inline void computeDeltas(void){
  static short SD[192], SS[192];
  for(int v=0;v<NV;v++){
    __m256i dd=_mm256_setzero_si256(), ss=_mm256_setzero_si256();
    __m256i d2=_mm256_setzero_si256(), s2=_mm256_setzero_si256();
    const short*plo=buf+OFF+1+16*v;
    for(int k=1;k<N;k++){
      __m256i lo=_mm256_loadu_si256((const __m256i*)(plo-k));
      __m256i hi=_mm256_loadu_si256((const __m256i*)(plo+k));
      __m256i s=_mm256_add_epi16(lo,hi);
      __m256i ck=_mm256_set1_epi16((short)C[k]);
      if(k&1){ dd=_mm256_add_epi16(dd,_mm256_mullo_epi16(ck,s)); ss=_mm256_add_epi16(ss,_mm256_mullo_epi16(s,s)); }
      else   { d2=_mm256_add_epi16(d2,_mm256_mullo_epi16(ck,s)); s2=_mm256_add_epi16(s2,_mm256_mullo_epi16(s,s)); }
    }
    __m256i D=_mm256_add_epi16(dd,d2), S=_mm256_add_epi16(ss,s2);
    _mm256_storeu_si256((__m256i*)(SD+16*v),D);
    _mm256_storeu_si256((__m256i*)(SS+16*v),S);
  }
  for(int j=1;j<=N;j++) d1[j]=4*(SS[j-1]-a[j]*SD[j-1]);
}
static int sumAbsC(void){ int s=0; for(int k=1;k<N;k++) s+=abs(C[k]); return s; }
static void deltas(void){ if(sumAbsC()<16000) computeDeltas(); else computeDeltasScalar(); }
static inline void applyFlip(int j){
  int aj=a[j];
  for(int k=1;k<N;k++){
    int s=0; int p=j-k; if(p>=1) s+=a[p]; p=j+k; if(p<=N) s+=a[p];
    C[k] += -2*aj*s;
  }
  a[j]=-aj; buf[OFF+j]=(short)a[j];
}
static void computeRConv(void){
  for(int t=0;t<N;t++){ int s=0; for(int i=1;i<=N-t;i++) s+=a[i]*a[i+t]; R[t]=s; }
  for(int u=2;u<=2*N;u++){ int s=0; int lo=u-N; if(lo<1)lo=1; int hi=u-1; if(hi>N)hi=N;
    for(int m=lo;m<=hi;m++) s+=a[m]*a[u-m]; Conv[u]=s; }
}
/* best improving 2-flip move; returns delta (<0 if improving) */
static int best2(int*pi,int*pj){
  computeRConv();
  int bd=0, bi=0, bj=0;
  for(int i=1;i<N;i++){
    int ai8=8*a[i], di=d1[i];
    int base=-(N-1); /* index offset for R */
    for(int j=i+1;j<=N;j++){
      int m=j-i;
      int smj = buf[OFF+i] + (short)((2*j-i<=N)?a[2*j-i]:0);
      int smi = (short)((2*i-j>=1)?a[2*i-j]:0) + a[j];
      int d = di+d1[j] + ai8*a[j]*(R[m] + Conv[i+j] + C[m]) - 16*a[i]*smj - 16*a[j]*smi;
      if(d<bd){ bd=d; bi=i; bj=j; }
    }
    (void)base;
  }
  g_evals2++;
  *pi=bi; *pj=bj; return bd;
}
static void saveBest(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=1;i<=N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void loadBest(void){
  FILE*f=fopen("/work/best.txt","r");
  if(!f) return;
  int i=1; int ch;
  while((ch=fgetc(f))!=EOF && i<=N){
    if(ch=='+'){ a[i++]=1; } else if(ch=='-'){ a[i++]=-1; }
  }
  fclose(f);
  if(i<=N) return;
  buildBuf(); computeC();
  bestE=energy();
  memcpy(bestA,a,sizeof a);
}

int main(int argc,char**argv){
  double tlim=(argc>1)?atof(argv[1]):10.0;
  unsigned seed=(argc>2)?(unsigned)atoi(argv[2]):1u;
  int maxkick=(argc>3)?atoi(argv[3]):8;
  int use2=(argc>4)?atoi(argv[4]):1;
  int check=(argc>5)?atoi(argv[5]):0;
  srand(seed);
  bestE=1LL<<60;
  loadBest();
  if(check){
    /* verify 2-flip formula */
    for(int trial=0;trial<20;trial++){
      for(int i=1;i<=N;i++) a[i]=(rand()&1)?1:-1;
      buildBuf(); computeC(); deltas();
      long long E=energy();
      for(int t=0;t<30;t++){
        int i=1+rand()%N, j=1+rand()%N; if(i==j) continue;
        if(i>j){int tmp=i;i=j;j=tmp;}
        computeRConv();
        int m=j-i;
        int smj = a[i] + ((2*j-i<=N)?a[2*j-i]:0);
        int smi = ((2*i-j>=1)?a[2*i-j]:0) + a[j];
        int form = d1[i]+d1[j] + 8*a[i]*a[j]*(R[m]+Conv[i+j]+C[m]) - 16*a[i]*smj - 16*a[j]*smi;
        applyFlip(i); applyFlip(j); long long E2=energy();
        if((long long)form != E2-E){ printf("BAD2 i=%d j=%d form=%d real=%lld\n",i,j,form,E2-E); return 1; }
        applyFlip(i); applyFlip(j); deltas();
        if(energy()!=E){ printf("restore fail\n"); return 1; }
      }
    }
    printf("CHECK2 OK\n"); return 0;
  }
  double t0=now();
  long long ils=0; int runs=0;
  int randInit=1;
  while(now()-t0<tlim){
    if(randInit){ for(int i=1;i<=N;i++) a[i]=(rand()&1)?1:-1; }
    else{
      memcpy(a,curA,sizeof a);
      int q=1+rand()%maxkick;
      for(int t=0;t<q;t++){ int j=1+rand()%N; a[j]=-a[j]; }
    }
    buildBuf(); computeC();
    long long E=energy();
    /* descend */
    for(;;){
      deltas();
      int bj=-1,bd=0;
      for(int j=1;j<=N;j++) if(d1[j]<bd){bd=d1[j];bj=j;}
      if(bj<0) break;
      applyFlip(bj); E+=bd;
    }
    if(use2){
      for(;;){
        int pi,pj; int bd=best2(&pi,&pj);
        if(bd>=0) break;
        applyFlip(pi); applyFlip(pj); E+=bd;
        for(;;){
          deltas();
          int bj=-1,bb=0;
          for(int j=1;j<=N;j++) if(d1[j]<bb){bb=d1[j];bj=j;}
          if(bj<0) break;
          applyFlip(bj); E+=bb;
        }
      }
    }
    ils++;
    if(E<bestE){
      bestE=E; memcpy(bestA,a,sizeof a); saveBest();
      printf("E=%lld t=%.2f ils=%lld\n",bestE,now()-t0,ils); fflush(stdout);
    }
    /* acceptance */
    static long long curE=1LL<<60;
    if(E<=curE){ curE=E; memcpy(curA,a,sizeof a); }
    else if((rand()%1000)<50){ curE=E; memcpy(curA,a,sizeof a); }
    runs++;
    if(runs>200 && (rand()%2000)==0){ randInit=1; }
    if(randInit && runs>10) randInit=0;
  }
  printf("FINAL bestE=%lld ils=%lld runs=%d evals2=%lld\n",bestE,ils,runs,g_evals2);
  return 0;
}
