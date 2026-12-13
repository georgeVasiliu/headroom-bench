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

static inline int hsum512(__m512i v){
  __m256i lo = _mm512_castsi512_si256(v);
  __m256i hi = _mm512_extracti64x4_epi64(v,1);
  __m256i s = _mm256_add_epi32(lo,hi);
  __m128i t = _mm_add_epi32(_mm256_castsi256_si128(s), _mm256_extracti128_si256(s,1));
  t = _mm_hadd_epi32(t,t); t = _mm_hadd_epi32(t,t);
  return _mm_cvtsi128_si32(t);
}

static inline int dot(const short*x, const short*y, int len){
  __m512i acc = _mm512_setzero_si512();
  int k=0;
  for(; k+32<=len; k+=32){
    __m512i xv = _mm512_loadu_si512((const void*)(x+k));
    __m512i yv = _mm512_loadu_si512((const void*)(y+k));
    acc = _mm512_add_epi32(acc, _mm512_madd_epi16(xv,yv));
  }
  if(k<len){
    __m512i xv = _mm512_loadu_si512((const void*)(x+k));
    __m512i yv = _mm512_loadu_si512((const void*)(y+k));
    acc = _mm512_add_epi32(acc, _mm512_madd_epi16(xv,yv));
  }
  return hsum512(acc);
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

static long long lastsave=-1;
static inline void note_best(void){
  if(E<bestE){
    bestE=E; memcpy(besta,a16,sizeof(short)*n);
    if(lastsave!=bestE){ save_best(); lastsave=bestE; }
  }
}

#define TSIZE (1u<<22)
static unsigned int *vtab;
static unsigned long long Zh[N];
static unsigned long long H;

int main(int argc,char**argv){
  double tlimit = argc>1 ? atof(argv[1]) : 30.0;
  rs = argc>2 ? strtoull(argv[2],0,10) : 88172645463325252ULL;
  if(!rs) rs = 123456789ULL;
  int tlo = argc>3 ? atoi(argv[3]) : 45;
  int thi = argc>4 ? atoi(argv[4]) : 135;
  long long stag = argc>5 ? atoll(argv[5]) : 20000;
  int sa_mode = argc>6 ? atoi(argv[6]) : 0;
  if(argc>10){ n = atoi(argv[10]); }
  double T0 = argc>7 ? atof(argv[7]) : 300.0;
  double T1 = argc>8 ? atof(argv[8]) : 1.0;
  double sa_share = argc>9 ? atof(argv[9]) : 0.0; /* fraction of blocks in SA */
  bestE = 1LL<<60;
  memset(a16,0,sizeof(a16)); memset(ra16,0,sizeof(ra16)); memset(C16,0,sizeof(C16));
  double t0 = elapsed();
  long long iters=0, restarts=0;
  long long iter=0;
  static int tabu[N];
  int first=1;
  if(argc>11){
    FILE*f=fopen("/work/cur_best.txt","r");
    if(f){ char buf[512]; if(fgets(buf,sizeof buf,f)){ for(int i=0;i<n;i++) besta[i]=(buf[i]=='+')?1:-1;
        memcpy(a16,besta,sizeof(short)*n); recompute_all(); bestE=E; first=0; } fclose(f); }
  }
  vtab = malloc(sizeof(unsigned int)*TSIZE);
  for(int i=0;i<n;i++){ Zh[i] = ((unsigned long long)rnd()<<32) ^ rnd(); }
  if(sa_mode==2){
    /* self-avoiding walk */
    while(elapsed()-t0 < tlimit){
      if(first){ for(int i=0;i<n;i++) a16[i] = (rnd()&1ULL)?1:-1; first=0; }
      else {
        memcpy(a16,besta,sizeof(short)*n);
        int nf = 2 + (int)(rnd()%(unsigned)(n/4));
        for(int t=0;t<nf;t++){ int p=(int)(rnd()%(unsigned)n); a16[p]=-a16[p]; }
      }
      recompute_all();
      note_best();
      memset(vtab,0,sizeof(unsigned int)*TSIZE);
      H=0; for(int i=0;i<n;i++) if(a16[i]<0) H ^= Zh[i];
      double sawend = elapsed() + 1.5;
      while(elapsed()-t0 < tlimit && elapsed() < sawend){
        unsigned int idx=(unsigned int)(H>>32)&(TSIZE-1), tag=(unsigned int)H;
        vtab[idx]=tag;
        int bd=INT_MAX,bp=-1,ties=0;
        for(int p=0;p<n;p++){
          unsigned long long hh = H ^ Zh[p];
          unsigned int ix=(unsigned int)(hh>>32)&(TSIZE-1), tg=(unsigned int)hh;
          if(vtab[ix]==tg) continue;
          int d = delta_flip(p);
          if(d<bd){ bd=d; bp=p; ties=1; }
          else if(d==bd){ ties++; if((rnd()%(unsigned)ties)==0) bp=p; }
        }
        if(bp<0) break;
        do_flip(bp);
        H ^= Zh[bp];
        E += bd; iters++;
        note_best();
      }
      restarts++;
    }
    fprintf(stderr,"bestE %lld iters %lld restarts %lld time %.1f\n", bestE, iters, restarts, elapsed()-t0);
    for(int i=0;i<n;i++) putchar(besta[i]>0?'+':'-');
    putchar('\n');
    return 0;
  }
  while(elapsed()-t0 < tlimit){
    int use_sa = (sa_share>0 && rndd()<sa_share);
    /* build start */
    if(first){ for(int i=0;i<n;i++) a16[i] = (rnd()&1ULL)?1:-1; first=0; }
    else {
      memcpy(a16,besta,sizeof(short)*n);
      int nf = 2 + (int)(rnd()%(unsigned)(n/5));
      for(int t=0;t<nf;t++){ int p=(int)(rnd()%(unsigned)n); a16[p]=-a16[p]; }
    }
    recompute_all();
    note_best();
    if(!use_sa){
      long long runbest = E;
      memset(tabu,0,sizeof(tabu));
      long long since=0;
      while(elapsed()-t0 < tlimit){
        int bd = INT_MAX, bp = -1, ties=0;
        int bd2 = INT_MAX, bp2 = -1; /* best ignoring tabu */
        for(int p=0;p<n;p++){
          int d = delta_flip(p);
          int istabu = (tabu[p] > iter);
          if(d < bd2){ bd2 = d; bp2 = p; }
          if(istabu && !(E + d < bestE)) continue;
          if(d < bd){ bd = d; bp = p; ties = 1; }
          else if(d == bd){ ties++; if((rnd()%(unsigned)ties)==0) bp = p; }
        }
        if(bp < 0){ bp = bp2; bd = bd2; }
        do_flip(bp);
        iter++; iters++;
        tabu[bp] = (int)(iter + tlo + (long long)(rnd()%(unsigned)(thi-tlo+1)));
        E += bd;
        note_best();
        since++;
        if(E < runbest){ runbest = E; since=0; }
        if(since > stag) break;
      }
      restarts++;
    } else {
      /* SA block: cool T0->T1 over ~stag*3 flips */
      long long budget = 2000000;
      long long cnt=0;
      double T = T0;
      double decay = pow(T1/T0, 1.0/(double)budget);
      long long blockend = iters + budget;
      while(iters < blockend){
        if((cnt & 4095)==0 && elapsed()-t0>=tlimit) break;
        cnt++;
        int p = (int)(rnd()%(unsigned)n);
        int d = delta_flip(p);
        if(d<=0 || rndd() < exp(-(double)d/T)){
          do_flip(p); E += d; iters++;
          note_best();
        }
        T *= decay;
      }
      restarts++;
    }
  }
  fprintf(stderr,"bestE %lld iters %lld restarts %lld time %.1f\n", bestE, iters, restarts, elapsed()-t0);
  for(int i=0;i<n;i++) putchar(besta[i]>0?'+':'-');
  putchar('\n');
  return 0;
}
