#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <math.h>
#include <immintrin.h>

#define N 178
static int pbuf[3*N + 64];
static int *p = pbuf + N + 32;     /* p[i]=a_i for 0..N-1, zero padded */
static int A32[1024];              /* a[i], 0 outside            */
static int B32[1024];              /* a[N-1-i], 0 outside        */
static int C32[1024];              /* C_k                        */
static int C[N];
static int bestseq[N];
static long long Ebest = (1LL<<60);
static uint64_t rs;
static const char *outfile;

static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }

static long long computeE(void){
  long long e=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c += p[i]*p[i+k]; C[k]=c; C32[k]=c; e += (long long)c*c; }
  return e;
}
static void syncArrays(void){
  memset(A32,0,sizeof(A32)); memset(B32,0,sizeof(B32));
  for(int i=0;i<N;i++){ A32[i]=p[i]; B32[N-1-i]=p[i]; }
}
static void saveBest(void){
  FILE *f=fopen(outfile,"w"); if(!f) return;
  for(int i=0;i<N;i++) fputc(bestseq[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static void recordBest(long long e){
  if(e<Ebest){ Ebest=e; for(int i=0;i<N;i++) bestseq[i]=p[i]; saveBest();
    fprintf(stderr,"  new E=%lld score=%lld\n", e, 15842000000LL/e); }
}
static inline int deltaE_scalar(int j){
  int aj=p[j], d=0;
  for(int k=1;k<N;k++){ int v=aj*(p[j+k]+p[j-k]); d += 4*v*(v-C[k]); }
  return d;
}
static inline void applyFlip(int j){
  int aj=p[j];
  for(int k=1;k<N;k++){ int v=aj*(p[j+k]+p[j-k]); C[k]-=2*v; C32[k]=C[k]; }
  p[j]=-aj; A32[j]=-aj; B32[N-1-j]=-aj;
}
static inline int deltaE(int j){
  const __m256i ajv = _mm256_set1_epi32(p[j]);
  __m256i acc = _mm256_setzero_si256();
  const int *u = A32 + j, *w = B32 + (N-1-j);
  for(int k=1;k<N;k+=8){
    __m256i uu = _mm256_loadu_si256((const __m256i*)(u+k));
    __m256i ww = _mm256_loadu_si256((const __m256i*)(w+k));
    __m256i cc = _mm256_loadu_si256((const __m256i*)(C32+k));
    __m256i v  = _mm256_mullo_epi32(ajv, _mm256_add_epi32(uu,ww));
    __m256i t  = _mm256_mullo_epi32(v, _mm256_sub_epi32(v,cc));
    acc = _mm256_add_epi32(acc, _mm256_slli_epi32(t,2));
  }
  __m128i s = _mm_add_epi32(_mm256_castsi256_si128(acc), _mm256_extracti128_si256(acc,1));
  s = _mm_hadd_epi32(s,s); s = _mm_hadd_epi32(s,s);
  return _mm_cvtsi128_si32(s);
}
static long long polish(long long cur){
  for(;;){ int bj=-1,bd=0;
    for(int j=0;j<N;j++){ int d=deltaE(j); if(d<bd){bd=d;bj=j;} }
    if(bj<0) return cur; applyFlip(bj); cur+=bd; }
}
static void randomInit(void){
  memset(pbuf,0,sizeof(pbuf));
  for(int i=0;i<N;i++) p[i]=(xr()&1)?1:-1;
  syncArrays(); C32[0]=0;
}

int main(int argc,char**argv){
  int mode = argc>1? atoi(argv[1]) : 0;
  rs = argc>2? strtoull(argv[2],0,10) : 12345; if(!rs) rs=12345;
  double T = argc>3? atof(argv[3]) : 10.0;
  outfile = argc>5? argv[5] : "best.txt";
  double t0=now(), tstop=t0+T;
  randomInit();
  long long cur = computeE();
  recordBest(cur);

  if(mode==9){ /* self test */
    for(int it=0;it<20000;it++){
      int j=(int)(xr()%N);
      int a1=deltaE(j), a2=deltaE_scalar(j);
      if(a1!=a2){ printf("MISMATCH j=%d avx=%d scalar=%d\n",j,a1,a2); return 1; }
      int j2=(int)(xr()%N);
      applyFlip(j2); cur += deltaE_scalar(j2)*0; /* noop */
      cur = computeE();
      if(cur<Ebest) recordBest(cur);
    }
    /* time the scan */
    double t1=now(); long long cnt=0;
    while(now()-t1<2.0){ for(int j=0;j<N;j++) cur+=0*deltaE(j); cnt+=N; }
    printf("OK scans/s=%.0f (%.2f us/scan)\n", cnt/(now()-t1), 1e6*(now()-t1)/cnt*N);
    return 0;
  }

  if(mode==0){ /* tabu search, best improvement over full neighbourhood */
    int ttmin = argc>6? atoi(argv[6]) : 5;
    int ttmax = argc>7? atoi(argv[7]) : 15;
    long long stag_limit = argc>8? (long long)atof(argv[8]) : 100000;
    int tabu[N]; for(int i=0;i<N;i++) tabu[i]=0;
    long long step=0, lastimp=0;
    while(now()<tstop){
      int bj=-1, bd=1<<30;
      for(int j=0;j<N;j++){
        int d=deltaE(j);
        if(tabu[j]>step && !(cur+d<Ebest)) continue;
        if(d<bd){ bd=d; bj=j; }
      }
      if(bj<0){ bj=(int)(xr()%N); bd=deltaE(bj); }
      applyFlip(bj); cur+=bd; step++;
      tabu[bj]=(int)(step + ttmin + (int)(xr()%(unsigned)(ttmax-ttmin+1)));
      if(cur<Ebest){ recordBest(cur); lastimp=step; }
      if(step-lastimp>stag_limit){
        if(Ebest<(1LL<<50)){
          memset(pbuf,0,sizeof(pbuf));
          for(int i=0;i<N;i++) p[i]=bestseq[i];
          int flips=5+(int)(xr()%15);
          for(int t=0;t<flips;t++){int j=(int)(xr()%N);p[j]=-p[j];}
          syncArrays();
        } else randomInit();
        cur=computeE(); for(int i=0;i<N;i++) tabu[i]=0; lastimp=step;
      }
      if((step&0xFFF)==0 && now()>=tstop) break;
    }
    long long e2=polish(cur); if(e2<Ebest) recordBest(e2);
    fprintf(stderr,"tabu steps=%lld Ebest=%lld\n", step, Ebest);
  } else if(mode==1){ /* SA */
    double T0 = argc>6? atof(argv[6]) : 300.0;
    double Tf = argc>7? atof(argv[7]) : 5.0;
    long long per = argc>8? (long long)atof(argv[8]) : 100000;
    unsigned thr[4096];
    int ncyc=0;
    while(now()<tstop){
      if(ncyc>0 && Ebest<(1LL<<50)){
        memset(pbuf,0,sizeof(pbuf));
        for(int i=0;i<N;i++) p[i]=bestseq[i];
        int flips=2+(int)(xr()%8);
        for(int t=0;t<flips;t++){int j=(int)(xr()%N);p[j]=-p[j];}
        syncArrays(); cur=computeE();
      } else { randomInit(); cur=computeE(); }
      ncyc++;
      double temp=T0;
      while(temp>Tf && now()<tstop){
        for(int q=0;q<4096;q++) thr[q]=(unsigned)(1048576.0*exp(-(double)q/temp));
        for(long long c=0;c<per;c++){
          int j=(int)(xr()%N);
          int d=deltaE(j);
          if(d<=0 || (int)(xr()&0xFFFFF) < (int)thr[d>4095?4095:d]){ applyFlip(j); cur+=d; if(cur<Ebest) recordBest(cur); }
        }
        temp*=0.95;
      }
      long long e2=polish(cur); if(e2<Ebest) recordBest(e2);
    }
    fprintf(stderr,"cycles=%d Ebest=%lld\n", ncyc, Ebest);
  }
  fprintf(stderr,"FINAL mode=%d E=%lld score=%lld\n", mode, Ebest, 15842000000LL/Ebest);
  return 0;
}
