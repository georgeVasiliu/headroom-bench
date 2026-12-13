#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <immintrin.h>

#define N 178
#define NV 12            /* 12 vectors of 16 int16 lanes = 192 >= N */

static short ap[1024];       /* padded: ap[N+j]=a[j] */
static short a16[256];       /* a[i], i<192, zero padded */
static int C[256];
static int a[N];
static int deltas[192];
static long long bestE;
static int bestSeq[N];
static int tabuUntil[N];
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int rndi(int m){return (int)(rnd()%(unsigned)m);}
static double tstart;
static inline double elapsed(void){return (double)clock()/CLOCKS_PER_SEC;}

static void savebest(const char *path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++) fputc(bestSeq[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
}

static long long calcE(void){
  long long e=0;
  for(int k=1;k<N;k++){
    int x=0;
    for(int i=0;i<N-k;i++) x+=a[i]*a[i+k];
    C[k]=x; e+=(long long)x*x;
  }
  return e;
}

static void syncBufs(void){
  memset(ap,0,sizeof(ap));
  memset(a16,0,sizeof(a16));
  for(int i=0;i<N;i++){ ap[N+i]=(short)a[i]; a16[i]=(short)a[i]; }
}

static inline void computeDeltas(void){
  __m256i acc16[NV];
  __m256i A32[2*NV];
  for(int v=0;v<NV;v++) acc16[v]=_mm256_setzero_si256();
  for(int v=0;v<2*NV;v++) A32[v]=_mm256_setzero_si256();
  const __m256i *pa = (const __m256i*)a16;
  for(int k=1;k<N;k++){
    __m256i ck = _mm256_set1_epi16((short)C[k]);
    const short *lo = ap + N - k;
    const short *hi = ap + N + k;
    for(int v=0;v<NV;v++){
      __m256i s = _mm256_add_epi16(_mm256_loadu_si256((const __m256i*)(lo+16*v)),
                                   _mm256_loadu_si256((const __m256i*)(hi+16*v)));
      __m256i t = _mm256_mullo_epi16(s, pa[v]);
      __m256i tt = _mm256_mullo_epi16(t,t);
      __m256i term = _mm256_slli_epi16(_mm256_sub_epi16(tt,_mm256_mullo_epi16(ck,t)),2);
      acc16[v] = _mm256_add_epi16(acc16[v], term);
    }
    if((k&15)==15){
      for(int v=0;v<NV;v++){
        A32[2*v]   = _mm256_add_epi32(A32[2*v],   _mm256_cvtepi16_epi32(_mm256_castsi256_si128(acc16[v])));
        A32[2*v+1] = _mm256_add_epi32(A32[2*v+1], _mm256_cvtepi16_epi32(_mm256_extracti128_si256(acc16[v],1)));
        acc16[v]=_mm256_setzero_si256();
      }
    }
  }
  for(int v=0;v<NV;v++){
    A32[2*v]   = _mm256_add_epi32(A32[2*v],   _mm256_cvtepi16_epi32(_mm256_castsi256_si128(acc16[v])));
    A32[2*v+1] = _mm256_add_epi32(A32[2*v+1], _mm256_cvtepi16_epi32(_mm256_extracti128_si256(acc16[v],1)));
  }
  for(int v=0;v<2*NV;v++) _mm256_storeu_si256((__m256i*)(deltas+8*v), A32[v]);
}

static inline void applyFlip(int j){
  int aj=a[j];
  for(int k=1;k<N;k++){
    int s=0; if(j-k>=0)s+=a[j-k]; if(j+k<N)s+=a[j+k];
    C[k] += -2*aj*s;
  }
  a[j]=-aj;
  ap[N+j]=(short)a[j]; a16[j]=(short)a[j];
}

#define EP 8
static int elite[EP][N]; static long long eliteE[EP]; static int esize=0;
static void eliteAdd(int *s,long long e){
  for(int i=0;i<esize;i++) if(eliteE[i]==e && memcmp(elite[i],s,sizeof(int)*N)==0) return;
  if(esize<EP){ memcpy(elite[esize],s,sizeof(int)*N); eliteE[esize]=e; esize++; return; }
  int w=0; for(int i=1;i<EP;i++) if(eliteE[i]>eliteE[w]) w=i;
  if(e<eliteE[w]){ memcpy(elite[w],s,sizeof(int)*N); eliteE[w]=e; }
}

static void tabu_run(double tlim, int tenLo, int tenHi, int stag, const char *path){
  long long e = calcE();
  syncBufs();
  memcpy(bestSeq,a,sizeof(a)); bestE=e;
  int bl_seq[N]; memcpy(bl_seq,a,sizeof(a)); long long bl=e;
  memset(tabuUntil,0,sizeof(tabuUntil));
  int lastImp=0;
  long long iters=0;
  for(long long iter=0;;iter++){
    if((iter&255)==0 && elapsed()>tlim) break;
    iters=iter;
    computeDeltas();
    int bestI=-1,bestIAny=-1; long long bd=0,bda=0;
    for(int i=0;i<N;i++){
      long long d=deltas[i];
      if(bestIAny<0||d<bda){bda=d;bestIAny=i;}
      if(tabuUntil[i]<=iter || e+d<bl){
        if(bestI<0||d<bd){bd=d;bestI=i;}
      }
    }
    int j = (bestI>=0)?bestI:bestIAny;
    long long d = (bestI>=0)?bd:bda;
    applyFlip(j);
    e+=d;
    tabuUntil[j]=(int)(iter+tenLo+rndi(tenHi-tenLo+1));
    if(e<bl){bl=e; memcpy(bl_seq,a,sizeof(a)); lastImp=(int)iter;}
    if(e<bestE){bestE=e; memcpy(bestSeq,a,sizeof(a)); savebest(path);}
    if((int)iter-lastImp>stag){
      eliteAdd(bl_seq,bl);
      int r=rndi(16);
      if(r<2){
        for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
      } else if(r<10 && esize>0){
        int w=rndi(esize);
        memcpy(a,elite[w],sizeof(a));
        int p=2+rndi(N/6);
        for(int t=0;t<p;t++){int q=rndi(N); a[q]=-a[q];}
      } else {
        memcpy(a,bl_seq,sizeof(a));
        int p=4+rndi(N/8);
        for(int t=0;t<p;t++){int q=rndi(N); a[q]=-a[q];}
      }
      e=calcE(); syncBufs();
      memcpy(bl_seq,a,sizeof(a)); bl=e;
      memset(tabuUntil,0,sizeof(tabuUntil));
      lastImp=(int)iter;
    }
  }
  fprintf(stderr,"iters=%lld\n",iters);
}

int main(int argc,char**argv){
  double tlim=(argc>1)?atof(argv[1]):10.0;
  int seed=(argc>2)?atoi(argv[2]):12345;
  int tenLo=(argc>3)?atoi(argv[3]):5;
  int tenHi=(argc>4)?atoi(argv[4]):15;
  int stag=(argc>5)?atoi(argv[5]):20000;
  const char*path=(argc>6)?argv[6]:"/work/best.txt";
  rs^=(unsigned long long)seed*0x9E3779B97F4A7C15ULL+12345ULL;
  for(int i=0;i<10;i++) rnd();
  tstart=elapsed();
  /* seed elite pool with Legendre sequence (mod 179) rotations */
  {
    int p=179; int leg[179];
    for(int i=1;i<p;i++){
      int q=0; for(int x=1;x<p;x++) if((x*x)%p==i){q=1;break;}
      leg[i]=q?1:-1;
    }
    long long bestS=1LL<<60; int bestRot[N];
    for(int r=0;r<N;r++){
      for(int i=0;i<N;i++) a[i]=leg[1+((i+r)%N)];
      long long e=calcE();
      if(e<bestS){bestS=e; memcpy(bestRot,a,sizeof(a));}
      eliteAdd(a,e);
      if(e<bestE){bestE=e; memcpy(bestSeq,a,sizeof(a));}
      /* reversal */
      for(int i=0;i<N/2;i++){int t=a[i];a[i]=a[N-1-i];a[N-1-i]=t;}
      e=calcE();
      if(e<bestS){bestS=e; memcpy(bestRot,a,sizeof(a));}
      eliteAdd(a,e);
      if(e<bestE){bestE=e; memcpy(bestSeq,a,sizeof(a));}
    }
    fprintf(stderr,"legendre best E=%lld esize=%d\n",bestS,esize);
  }
  for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
  tabu_run(tlim,tenLo,tenHi,stag,path);
  printf("best E=%lld score=%lld\n",bestE,15842000000LL/bestE);
  return 0;
}
