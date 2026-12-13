#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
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
    // safe: padded with zeros, load full 16 anyway
    __m256i xv = _mm256_loadu_si256((const __m256i*)(x+k));
    __m256i yv = _mm256_loadu_si256((const __m256i*)(y+k));
    acc = _mm256_add_epi32(acc, _mm256_madd_epi16(xv,yv));
  }
  return hsum256(acc);
}

/* delta of flipping position p (0-based) */
static inline int delta_flip(int p){
  int len1 = n-1-p;      /* d=1..len1 : C[d]*a[p+d] */
  int len2 = p;          /* d=1..len2 : C[d]*a[p-d] */
  int m = len1<len2?len1:len2;
  int s1 = dot(C16+1, a16+p+1, len1);
  int s2 = dot(C16+1, ra16+n-p, len2);
  int cr = dot(a16+p+1, ra16+n-p, m);
  int S = s1+s2;
  long long d = -4LL*a16[p]*S + 4LL*(n-1) + 8LL*cr;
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
  for(int k=1;k<n;k++) ra16[n-1-k] = a16[k];
  ra16[n-1]=a16[0];
}

static double elapsed(void){ return (double)clock()/CLOCKS_PER_SEC; }

int main(int argc,char**argv){
  double tlimit = argc>1 ? atof(argv[1]) : 30.0;
  rs = argc>2 ? strtoull(argv[2],0,10) : 88172645463325252ULL;
  if(!rs) rs = 123456789ULL;
  int tlo = argc>3 ? atoi(argv[3]) : 40;
  int thi = argc>4 ? atoi(argv[4]) : 90;
  int stag = argc>5 ? atoi(argv[5]) : 4000;
  int mode = argc>6 ? atoi(argv[6]) : 0; /* 0: random restart, 1: perturb best */
  bestE = 1LL<<60;
  long long iters=0, restarts=0;
  double t0 = elapsed();
  int tabu[N];
  long long iter = 0;
  memset(a16,0,sizeof(a16)); memset(ra16,0,sizeof(ra16)); memset(C16,0,sizeof(C16));
  while(elapsed()-t0 < tlimit){
    if(mode==1 && restarts>0 && (rnd()%2)){
      memcpy(a16,besta,sizeof(short)*n);
      int nf = 2 + (int)(rnd()%(unsigned)(n/4));
      for(int t=0;t<nf;t++){ int p=(int)(rnd()%(unsigned)n); a16[p]=-a16[p]; }
      a16[0]=1;
      recompute_all();
    } else {
      for(int i=0;i<n;i++) a16[i] = (rnd()&1ULL)?1:-1;
      a16[0]=1;
      recompute_all();
    }
    if(E < bestE){ bestE=E; memcpy(besta,a16,sizeof(short)*n); }
    int runbest = (int)E;
    memset(tabu,0,sizeof(tabu));
    int since = 0;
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
      tabu[bp] = (int)iter + tlo + (int)(rnd()%(unsigned)(thi-tlo+1));
      E += bd;
      if(E < bestE){ bestE = E; memcpy(besta,a16,sizeof(short)*n); since=0; runbest=(int)E; }
      else { since++; if(E < runbest){ runbest=(int)E; since=0; } }
      if(since > stag) break;
    }
    restarts++;
  }
  fprintf(stderr,"bestE %lld iters %lld restarts %lld time %.1f\n", bestE, iters, restarts, elapsed()-t0);
  for(int i=0;i<n;i++) putchar(besta[i]>0?'+':'-');
  putchar('\n');
  return 0;
}
