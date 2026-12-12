#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <limits.h>
#include <immintrin.h>

#define MAXL 200

static int L;
static int16_t x[MAXL];    /* +-1 */
static int16_t xr[MAXL];   /* reversed */
static int16_t C[MAXL];    /* C[0]=0, C[k] for k=1..L-1 */
static int32_t T[MAXL];
static int32_t Q[MAXL];
static int32_t tabu[MAXL];

static uint64_t rs;
static inline uint32_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (uint32_t)(rs>>32); }
static inline uint32_t rndn(uint32_t m){ return rnd()%m; }

static inline int32_t hsum256(__m256i v){
  __m128i lo=_mm256_castsi256_si128(v), hi=_mm256_extracti128_si256(v,1);
  __m128i s=_mm_add_epi32(lo,hi);
  s=_mm_hadd_epi32(s,s); s=_mm_hadd_epi32(s,s);
  return _mm_cvtsi128_si32(s);
}
static inline int32_t dot16(const int16_t*a,const int16_t*b,int len){
  __m256i acc=_mm256_setzero_si256();
  int i=0;
  for(;i+16<=len;i+=16){
    __m256i va=_mm256_loadu_si256((const __m256i*)(a+i));
    __m256i vb=_mm256_loadu_si256((const __m256i*)(b+i));
    acc=_mm256_add_epi32(acc,_mm256_madd_epi16(va,vb));
  }
  int32_t s=hsum256(acc);
  for(;i<len;i++) s+=(int32_t)a[i]*b[i];
  return s;
}
static void setx(int p,int v){ x[p]=v; xr[L-1-p]=v; }
static long long energy(void){ long long e=0; for(int k=1;k<L;k++) e+=(long long)C[k]*C[k]; return e; }
static void recompute_C(void){
  for(int k=1;k<L;k++){ int32_t s=0; for(int p=0;p+k<L;p++) s+=(int32_t)x[p]*x[p+k]; C[k]=s; }
}
static void computeTQ(void){
  for(int p=0;p<L;p++){
    const int16_t *xa = xr + (L-p);
    int32_t t = dot16(xa, C+1, p);
    t += dot16(x+p+1, C+1, L-1-p);
    int m = p < L-1-p ? p : L-1-p;
    int32_t s = (m>0)? dot16(xa, x+p+1, m) : 0;
    T[p]=t; Q[p]=(L-1)+2*s;
  }
}
static inline int32_t deltaE(int p){ return -4*(int32_t)x[p]*T[p]+4*Q[p]; }
static void flip(int p){
  int xp=x[p];
  int16_t mult = (int16_t)(-2*xp);
  __m256i vm=_mm256_set1_epi16(mult);
  /* k=1..p: C[k] += mult * x[p-k] ; k=1..L-1-p: C[k] += mult*x[p+k] */
  int k=1;
  /* left part: source xr[L-p .. L-1] (x[p-1], x[p-2], ...) */
  const int16_t *src = xr + (L-p);
  for(;k+16<=p+1;k+=16){
    __m256i v=_mm256_loadu_si256((const __m256i*)(src+(k-1)));
    __m256i c=_mm256_loadu_si256((const __m256i*)(C+k));
    c=_mm256_add_epi16(c,_mm256_mullo_epi16(vm,v));
    _mm256_storeu_si256((__m256i*)(C+k),c);
  }
  for(;k<=p;k++) C[k]+= (int16_t)(mult*x[p-k]);
  k=1;
  for(;k+16<=L-p;k+=16){
    __m256i v=_mm256_loadu_si256((const __m256i*)(x+p+k));
    __m256i c=_mm256_loadu_si256((const __m256i*)(C+k));
    c=_mm256_add_epi16(c,_mm256_mullo_epi16(vm,v));
    _mm256_storeu_si256((__m256i*)(C+k),c);
  }
  for(;k<L-p;k++) C[k]+= (int16_t)(mult*x[p+k]);
  setx(p,-xp);
}

static long long bestE=LLONG_MAX;
static int16_t bestx[MAXL];
static const char*outpath;
static void savebest(void){
  FILE*f=fopen(outpath,"w"); if(!f) return;
  for(int i=0;i<L;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

int main(int argc,char**argv){
  /* labs3 tlimit seed tlo thi ipr outpath [initfile] */
  double tlimit = argc>1?atof(argv[1]):10.0;
  uint64_t seed = argc>2?strtoull(argv[2],0,10):1;
  int tlo = argc>3?atoi(argv[3]):8;
  int thi = argc>4?atoi(argv[4]):16;
  long long ipr = argc>5?atoll(argv[5]):0;
  outpath = argc>6?argv[6]:"/work/best.txt";
  const char*initfile = argc>7?argv[7]:NULL;
  L=178;
  if(ipr<=0) ipr=200LL*L;
  rs = seed*2654435761u + 88172645463325252ULL; if(!rs) rs=1;
  for(int i=0;i<10;i++) rnd();

  int16_t initx[MAXL]; int haveInit=0;
  if(initfile){ FILE*f=fopen(initfile,"r");
    if(f){ int c,cnt=0; while((c=fgetc(f))!=EOF&&cnt<L){ if(c=='+')initx[cnt++]=1; else if(c=='-')initx[cnt++]=-1;} fclose(f); if(cnt==L) haveInit=1; } }
  { FILE*f=fopen(outpath,"r");
    if(f){ int c,cnt=0; int16_t tmp[MAXL]; while((c=fgetc(f))!=EOF&&cnt<L){ if(c=='+')tmp[cnt++]=1; else if(c=='-')tmp[cnt++]=-1;} fclose(f);
      if(cnt==L){ for(int i=0;i<L;i++){ x[i]=tmp[i]; xr[L-1-i]=tmp[i]; bestx[i]=tmp[i]; } recompute_C(); bestE=energy(); } } }

  clock_t t0=clock(); long long iters=0, restarts=0;
  while(1){
    if(((double)(clock()-t0))/CLOCKS_PER_SEC>tlimit) break;
    if(haveInit && (restarts&1)){ for(int i=0;i<L;i++) setx(i,initx[i]); int np=1+rndn(L/8); for(int t=0;t<np;t++){int p=rndn(L); setx(p,-x[p]);} }
    else { for(int i=0;i<L;i++) setx(i,(rnd()&1)?1:-1); }
    recompute_C();
    long long E=energy(); long long runbest=E;
    for(int i=0;i<L;i++) tabu[i]=0;
    for(long long it=1; it<=ipr; it++){
      computeTQ();
      int bp=-1; int32_t bd=INT_MAX;
      for(int p=0;p<L;p++){
        int32_t d=deltaE(p);
        if(tabu[p]>=it && !(E+d<runbest)) continue;
        if(d<bd){bd=d;bp=p;}
      }
      if(bp<0){ for(int p=0;p<L;p++){int32_t d=deltaE(p); if(d<bd){bd=d;bp=p;}} }
      flip(bp); E+=bd;
      tabu[bp]=(int32_t)(it+tlo+rndn(thi-tlo+1));
      if(E<runbest){ runbest=E;
        if(E<bestE){ bestE=E; for(int i=0;i<L;i++) bestx[i]=x[i]; savebest(); } }
      iters++;
    }
    restarts++;
  }
  double el=((double)(clock()-t0))/CLOCKS_PER_SEC;
  fprintf(stderr,"bestE=%lld iters=%lld restarts=%lld time=%.2f rate=%.0f/s\n",bestE,iters,restarts,el,iters/el);
  for(int i=0;i<L;i++) putchar(bestx[i]>0?'+':'-');
  putchar('\n');
  return 0;
}
