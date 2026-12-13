#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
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

static inline int deltaOne(int j){
  int aj=a[j]; int t=0;
  for(int k=1;k<N;k++){
    int s=0; int p=j-k; if(p>=1) s+=a[p]; p=j+k; if(p<=N) s+=a[p];
    if(s) t += s*(s-aj*C[k]);
  }
  return 4*t;
}
static inline void applyFlip(int j){
  int aj=a[j];
  for(int k=1;k<N;k++){
    int s=0; int p=j-k; if(p>=1) s+=a[p]; p=j+k; if(p<=N) s+=a[p];
    C[k] += -2*aj*s;
  }
  a[j]=-aj; buf[OFF+j]=(short)a[j];
}
static void computeDeltasScalar(void){
  for(int j=1;j<=N;j++) dlt[j]=deltaOne(j);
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
static void saveBest(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=1;i<=N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static int sumAbsC(void){ int s=0; for(int k=1;k<N;k++) s+=abs(C[k]); return s; }
static void deltas(void){ if(sumAbsC()<16000) computeDeltas(); else computeDeltasScalar(); }

static long long quench(void){
  long long E=energy();
  for(int step=0;step<4000;step++){
    deltas();
    int bj=1,bd=dlt[1];
    for(int j=2;j<=N;j++) if(dlt[j]<bd){bd=dlt[j];bj=j;}
    if(bd>=0) break;
    applyFlip(bj); E+=bd;
  }
  return E;
}

/* SA tables */
static double expTab[2048];
static void initExpTab(void){ for(int i=0;i<2048;i++) expTab[i]=exp(-(double)i/64.0); }

int main(int argc,char**argv){
  double tlim=(argc>1)?atof(argv[1]):10.0;
  unsigned seed=(argc>2)?(unsigned)atoi(argv[2]):1u;
  int mode=(argc>3)?atoi(argv[3]):1;
  double T0=(argc>4)?atof(argv[4]):400.0;
  double T1=(argc>5)?atof(argv[5]):2.0;
  double cool=(argc>6)?atof(argv[6]):0.92;
  int sweeps=(argc>7)?atoi(argv[7]):6;
  int tmin=(argc>8)?atoi(argv[8]):10;
  int tmax=(argc>9)?atoi(argv[9]):20;
  int perturb=(argc>10)?atoi(argv[10]):8;
  srand(seed); initExpTab();
  double t0=now();
  bestE=1LL<<60;
  { FILE*f=fopen("/work/best.txt","r"); int i=1,ch;
    if(f){ while((ch=fgetc(f))!=EOF && i<=N){ if(ch=='+')a[i++]=1; else if(ch=='-')a[i++]=-1; } fclose(f);
      if(i>N){ buildBuf(); computeC(); long long e=energy(); if(e<bestE){ bestE=e; memcpy(bestA,a,sizeof a); printf("loaded E=%lld\n",e); } } } }
  long long moves=0; int runs=0;
  int randInit=1;
  while(now()-t0<tlim){
    if(randInit){ for(int i=1;i<=N;i++) a[i]=(rand()&1)?1:-1; }
    else{
      for(int i=1;i<=N;i++) a[i]=bestA[i];
      int q=1+rand()%perturb;
      for(int t=0;t<q;t++){ int j=1+rand()%N; a[j]=-a[j]; }
    }
    buildBuf(); computeC();
    long long E=energy();
    if(mode==1){
      double T=T0;
      while(T>T1){
        for(int s=0;s<sweeps;s++){
          for(int m=0;m<N;m++){
            int j=1+rand()%N;
            int d=deltaOne(j);
            moves++;
            if(d<=0){ applyFlip(j); E+=d; }
            else{
              int idx=(int)(d*64.0/T);
              if(idx<2047){
                double u=(double)rand()/((double)RAND_MAX+1.0);
                if(u<expTab[idx]){ applyFlip(j); E+=d; }
              }
            }
          }
          if((s&3)==0 && now()-t0>=tlim) break;
        }
        T*=cool;
        if(now()-t0>=tlim) break;
      }
      long long Eq=quench();
      if(Eq<bestE){ bestE=Eq; memcpy(bestA,a,sizeof a); saveBest();
        printf("E=%lld run=%d t=%.2f moves=%lld\n",bestE,runs,now()-t0,moves); fflush(stdout); }
    } else if(mode==2){
      static int tabu[N+2]; memset(tabu,0,sizeof tabu);
      static int rbA[N+2]; memcpy(rbA,a,sizeof a);
      long long runBest=E;
      int D=(int)T0;
      for(long long it=1;;it++){
        moves++;
        deltas();
        int bj=-1, bd=0x7fffffff;
        for(int j=1;j<=N;j++){
          int d=dlt[j];
          if(tabu[j]>it && E+d>=runBest) continue;
          if(d<bd || (d==bd && (rand()&1))){ bd=d; bj=j; }
        }
        if(bj<0){ bj=1+rand()%N; bd=dlt[bj]; }
        applyFlip(bj); E+=bd;
        tabu[bj]=it+tmin+rand()%(tmax-tmin+1);
        if(E<runBest){ runBest=E; memcpy(rbA,a,sizeof a);
          if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof a); saveBest();
            printf("E=%lld run=%d t=%.2f moves=%lld\n",bestE,runs,now()-t0,moves); fflush(stdout); } }
        if(E>runBest+D){
          memcpy(a,rbA,sizeof a);
          int q=2+rand()%perturb;
          for(int t=0;t<q;t++){ int j=1+rand()%N; a[j]=-a[j]; }
          buildBuf(); computeC(); E=energy();
          memset(tabu,0,sizeof tabu);
          it=0;
        }
        if((it&255)==0 && now()-t0>=tlim) break;
      }
    } else {
      static int tabu[N+2]; memset(tabu,0,sizeof tabu);
      long long lastImp=0;
      long long runBest=E;
      for(long long it=1; it<100000000LL; it++){
        moves++;
        deltas();
        int bj=-1, bd=0x7fffffff;
        for(int j=1;j<=N;j++){
          int d=dlt[j];
          if(tabu[j]>it && E+d>=runBest) continue;
          if(d<bd || (d==bd && (rand()&1))){ bd=d; bj=j; }
        }
        if(bj<0){ bj=1+rand()%N; bd=dlt[bj]; }
        applyFlip(bj); E+=bd;
        tabu[bj]=it+tmin+rand()%(tmax-tmin+1);
        if(E<runBest) runBest=E;
        if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof a); saveBest();
          printf("E=%lld run=%d t=%.2f moves=%lld\n",bestE,runs,now()-t0,moves); fflush(stdout); lastImp=it; }
        if(it-lastImp>300000) break;
        if((it&255)==0 && now()-t0>=tlim) break;
      }
    }
    runs++;
    if(runs>=4) randInit=0;
  }
  printf("FINAL bestE=%lld moves=%lld runs=%d\n",bestE,moves,runs);
  return 0;
}
