#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <math.h>
#include <time.h>
#include <immintrin.h>

#define N 178
#define PAD 32
static int n = N;
static short a16[N+PAD];
static short ra16[N+PAD];
static short C16[N+PAD];
static long long E;
static long long bestE;
static short besta[N];
static unsigned long long rs;

static inline unsigned long long rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs; }
static inline double rndd(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void recompute_all(void){
  for(int i=0;i<n;i++) ra16[i] = a16[n-1-i];
  for(int k=1;k<n;k++){ int c=0; for(int i=0;i+k<n;i++) c += a16[i]*a16[i+k]; C16[k]=c; }
  E=0; for(int k=1;k<n;k++) E += (long long)C16[k]*C16[k];
}

static inline int hsum256(__m256i v){
  __m128i lo = _mm256_castsi256_si128(v);
  __m128i hi = _mm256_extracti128_si256(v,1);
  __m128i s = _mm_add_epi32(lo,hi);
  s = _mm_hadd_epi32(s,s);
  s = _mm_hadd_epi32(s,s);
  return _mm_cvtsi128_si32(s);
}

static inline int dot(const short*x, const short*y, int len){
  __m256i acc = _mm256_setzero_si256();
  int k=0;
  for(; k+16<=len; k+=16){
    __m256i xv = _mm256_loadu_si256((const __m256i*)(x+k));
    __m256i yv = _mm256_loadu_si256((const __m256i*)(y+k));
    acc = _mm256_add_epi32(acc, _mm256_madd_epi16(xv,yv));
  }
  if(k<len){
    __m256i xv = _mm256_loadu_si256((const __m256i*)(x+k));
    __m256i yv = _mm256_loadu_si256((const __m256i*)(y+k));
    acc = _mm256_add_epi32(acc, _mm256_madd_epi16(xv,yv));
  }
  return hsum256(acc);
}

static inline int delta_flip(int p){
  int len1 = n-1-p;
  int len2 = p;
  int m = len1<len2?len1:len2;
  int s1 = dot(C16+1, a16+p+1, len1);
  int s2 = dot(C16+1, ra16+n-p, len2);
  int cr = dot(a16+p+1, ra16+n-p, m);
  int S = s1+s2;
  return (int)(-4LL*a16[p]*S + 4LL*(n-1) + 8LL*cr);
}

/* scalar single-flip delta, O(n) */
static inline int delta_one(int p){
  int ap = a16[p];
  long long d = 0;
  for(int k=1;k<n;k++){
    int s=0;
    if(p+k<n) s += a16[p+k];
    if(p-k>=0) s += a16[p-k];
    if(s){ int dk = -2*ap*s; d += 2*C16[k]*dk + dk*dk; }
  }
  return (int)d;
}

static inline void do_flip(int p){
  int ap = a16[p];
  for(int k=1;k<n;k++){
    int s=0;
    if(p+k<n) s += a16[p+k];
    if(p-k>=0) s += a16[p-k];
    if(s) C16[k] += -2*ap*s;
  }
  a16[p] = (short)-ap;
  for(int i=0;i<n;i++) ra16[n-1-i]=a16[i];
}

static double elapsed(void){ return (double)clock()/CLOCKS_PER_SEC; }

static void save_best(void){
  FILE*f=fopen("/work/cur_best.txt","w");
  if(!f) return;
  for(int i=0;i<n;i++) fputc(besta[i]>0?'+':'-',f);
  fputc('\n',f);
  fprintf(f,"%lld\n",bestE);
  fclose(f);
}

static inline void note_best(long long *lastsave){
  if(E<bestE){
    bestE=E; memcpy(besta,a16,sizeof(short)*n);
    if(*lastsave!=bestE){ save_best(); *lastsave=bestE; }
  }
}

int main(int argc,char**argv){
  double tlimit = argc>1 ? atof(argv[1]) : 30.0;
  rs = argc>2 ? strtoull(argv[2],0,10) : 88172645463325252ULL;
  if(!rs) rs = 123456789ULL;
  int mode = argc>3 ? atoi(argv[3]) : 0;      /* 0 tabu, 1 SA */
  int tlo = argc>4 ? atoi(argv[4]) : 40;
  int thi = argc>5 ? atoi(argv[5]) : 90;
  long long stag = argc>6 ? atoll(argv[6]) : 4000;
  double T0 = argc>7 ? atof(argv[7]) : 10.0;
  double T1 = argc>8 ? atof(argv[8]) : 0.3;
  int ncycles = argc>9 ? atoi(argv[9]) : 1;
  bestE = 1LL<<60;
  long long lastsave=-1;
  memset(a16,0,sizeof(a16)); memset(ra16,0,sizeof(ra16)); memset(C16,0,sizeof(C16));
  double t0 = elapsed();
  long long iters=0, restarts=0, att=0;
  long long iter=0;
  int tabu[N];
  if(mode==0){
    while(elapsed()-t0 < tlimit){
      if(restarts>0 && (rnd()&1ULL)){
        memcpy(a16,besta,sizeof(short)*n);
        int nf = 2 + (int)(rnd()%(unsigned)(n/6));
        for(int t=0;t<nf;t++){ int p=(int)(rnd()%(unsigned)n); a16[p]=-a16[p]; }
        recompute_all();
      } else {
        for(int i=0;i<n;i++) a16[i] = (rnd()&1ULL)?1:-1;
        recompute_all();
      }
      note_best(&lastsave);
      long long runbest = E;
      memset(tabu,0,sizeof(tabu));
      long long since=0;
      while(elapsed()-t0 < tlimit){
        int bd = INT_MAX, bp = -1, ties=0;
        for(int p=0;p<n;p++){
          int d = delta_flip(p);
          if(tabu[p] > iter && !(E + d < bestE)) continue;
          if(d < bd){ bd = d; bp = p; ties = 1; }
          else if(d == bd){ ties++; if((rnd()%(unsigned)ties)==0) bp = p; }
        }
        if(bp < 0) break;
        do_flip(bp);
        iter++; iters++;
        tabu[bp] = (int)(iter + tlo + (long long)(rnd()%(unsigned)(thi-tlo+1)));
        E += bd;
        note_best(&lastsave);
        since++;
        if(E < runbest){ runbest = E; since=0; }
        if(since > stag) break;
      }
      restarts++;
    }
  } else {
    /* SA with repeated cooling cycles */
    double tstart = elapsed();
    double cyclelen = tlimit/ncycles;
    int cycle=0;
    while(elapsed()-t0 < tlimit){
      if(cycle==0 || !(rnd()&1ULL)){
        for(int i=0;i<n;i++) a16[i] = (rnd()&1ULL)?1:-1;
      } else {
        memcpy(a16,besta,sizeof(short)*n);
        int nf = 1 + (int)(rnd()%(unsigned)(n/8));
        for(int t=0;t<nf;t++){ int p=(int)(rnd()%(unsigned)n); a16[p]=-a16[p]; }
      }
      recompute_all();
      note_best(&lastsave);
      double cs = elapsed();
      double T = T0;
      long long cnt=0;
      while(1){
        if((cnt & 1023)==0){
          double frac = (elapsed()-cs)/cyclelen;
          if(frac>1.0) break;
          T = T0*pow(T1/T0, frac);
          if(elapsed()-t0 >= tlimit) break;
        }
        cnt++; att++;
        int p = (int)(rnd()%(unsigned)n);
        int d = delta_one(p);
        if(d<=0 || rndd() < exp(-(double)d/T)){
          do_flip(p); E += d; iters++;
          note_best(&lastsave);
        }
      }
      cycle++;
    }
  }
  fprintf(stderr,"bestE %lld iters %lld restarts %lld time %.1f att %lld\n", bestE, iters, restarts, elapsed()-t0, att);
  printf("%lld\n", bestE);
  return 0;
}
