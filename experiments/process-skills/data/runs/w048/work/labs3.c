#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <immintrin.h>

#define MAXN 512
static int N, W;
static int16_t A[MAXN+64];
static int32_t C[MAXN];
static int64_t E;
static int16_t UP[2*MAXN+128];
static int16_t DN[2*MAXN+128];
static int32_t d32[MAXN+64];
static int tabu[MAXN+64];
static int16_t bestA[MAXN+64];
static int64_t bestE;
static uint64_t rs;
static const char* outpath;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void loadseq(const int16_t* src){
  memset(UP,0,sizeof(UP)); memset(DN,0,sizeof(DN));
  for(int i=0;i<W+16;i++) A[i]=0;
  for(int i=0;i<N;i++){ A[i]=src[i]; UP[i]=src[i]; DN[N-1+i]=src[i]; }
  for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++) s+=A[i]*A[i+k]; C[k]=s;}
  E=0; for(int k=1;k<N;k++) E+=(int64_t)C[k]*C[k];
}

static void saveBest(void){
  FILE*f=fopen(outpath,"w");
  if(!f) return;
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
}

static inline void flushacc(__m256i acc, int32_t* d, int pb){
  __m128i lo = _mm256_castsi256_si128(acc);
  __m128i hi = _mm256_extracti128_si256(acc,1);
  __m256i dl = _mm256_cvtepi16_epi32(lo);
  __m256i dh = _mm256_cvtepi16_epi32(hi);
  __m256i c0 = _mm256_loadu_si256((__m256i*)(d+pb));
  __m256i c1 = _mm256_loadu_si256((__m256i*)(d+pb+8));
  _mm256_storeu_si256((__m256i*)(d+pb), _mm256_add_epi32(c0,dl));
  _mm256_storeu_si256((__m256i*)(d+pb+8), _mm256_add_epi32(c1,dh));
}

static void scan(void){
  int32_t *d = d32;
  for(int p=0;p<W+16;p++) d[p]=0;
  const int16_t *DNbase = DN + (N-1);
  for(int pb=0; pb<W; pb+=16){
    __m256i ap = _mm256_loadu_si256((const __m256i*)(A+pb));
    __m256i acc = _mm256_setzero_si256();
    int cnt=0;
    for(int k=1;k<N;k++){
      __m256i ck = _mm256_set1_epi16((short)C[k]);
      __m256i t1 = _mm256_loadu_si256((const __m256i*)(UP+pb+k));
      __m256i t2 = _mm256_loadu_si256((const __m256i*)(DNbase+pb-k));
      __m256i t = _mm256_add_epi16(t1,t2);
      __m256i diff = _mm256_sub_epi16(t, _mm256_mullo_epi16(ap,ck));
      acc = _mm256_add_epi16(acc, _mm256_mullo_epi16(t,diff));
      if(++cnt==64){ flushacc(acc,d,pb); acc=_mm256_setzero_si256(); cnt=0; }
    }
    if(cnt) flushacc(acc,d,pb);
  }
  for(int p=0;p<N;p++) d[p]*=4;
}

static inline void doflip(int p){
  int ap=A[p]; int kmax=N-1;
  int m = p < kmax-p ? p : kmax-p;
  int K = kmax - m;
  for(int k=1;k<=m;k++){ int t=A[p+k]+A[p-k]; C[k] -= 2*ap*t; }
  if(p>m){ for(int k=m+1;k<=K;k++){ int t=A[p-k]; C[k] -= 2*ap*t; } }
  else { for(int k=m+1;k<=K;k++){ int t=A[p+k]; C[k] -= 2*ap*t; } }
  A[p]=-ap; UP[p]=-ap; DN[N-1+p]=-ap;
  E += d32[p];
}

int main(int argc,char**argv){
  if(argc<8){ fprintf(stderr,"usage: n seed tlim T stag mode out [initfile]\n"); return 1; }
  N=atoi(argv[1]); rs=(uint64_t)strtoull(argv[2],0,10); double tlim=atof(argv[3]);
  int T=atoi(argv[4]); long long stag=atoll(argv[5]); int mode=atoi(argv[6]); outpath=argv[7];
  W = ((N+15)/16)*16;
  double t0=now();
  bestE = 1LL<<60;
  int16_t cur[MAXN+64];
  int haveInit=0;
  if(argc>8){
    FILE*f=fopen(argv[8],"r");
    if(f){ int i=0,c; while((c=fgetc(f))!=EOF && i<N){ if(c=='+') cur[i++]=1; else if(c=='-') cur[i++]=-1; } fclose(f); if(i==N) haveInit=1; }
  }
  if(haveInit){
    loadseq(cur);
    bestE=E; memcpy(bestA,A,sizeof(int16_t)*N); saveBest();
  }
  long long iters=0; int restart=0;
  while(now()-t0 < tlim){
    restart++;
    if(haveInit && (restart&1)==1){
      memcpy(cur,bestA,sizeof(int16_t)*N);
      int fl = 2 + (int)(rnd()%(N/6));
      for(int j=0;j<fl;j++){ int p=(int)(rnd()%N); cur[p]=-cur[p]; }
    } else if(mode==1 && bestE<(1LL<<59)){
      memcpy(cur,bestA,sizeof(int16_t)*N);
      int fl = 1 + (int)(rnd()%(N/4));
      for(int j=0;j<fl;j++){ int p=(int)(rnd()%N); cur[p]=-cur[p]; }
    } else {
      for(int i=0;i<N;i++) cur[i]=(rnd()&1)?1:-1;
    }
    loadseq(cur);
    memset(tabu,0,sizeof(tabu));
    long long locbest=E, lastimp=0, it=0;
    while(1){
      it++; iters++;
      scan();
      int bestp=-1, bestd=0;
      for(int p=0;p<N;p++){
        int d=d32[p];
        if(tabu[p]>it){ if(E+d<bestE && (bestp<0 || d<bestd)){bestp=p;bestd=d;} }
        else { if(bestp<0 || d<bestd){bestp=p;bestd=d;} }
      }
      if(bestp<0) bestp=0;
      doflip(bestp);
      tabu[bestp]=(int)it+T+(int)(rnd()%(unsigned)T);
      if(E<bestE){ bestE=E; memcpy(bestA,A,sizeof(int16_t)*N); saveBest(); }
      if(E<locbest){ locbest=E; lastimp=it; }
      if(it-lastimp>stag) break;
      if((it&0xFFFF)==0 && now()-t0>=tlim) break;
    }
  }
  fprintf(stderr,"iters %lld bestE %ld restarts %d\n",iters,(long)bestE,restart);
  return 0;
}
