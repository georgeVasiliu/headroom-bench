#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <immintrin.h>

#define N 178
#define M 89          /* half length */
#define NV 12         /* vectors for main kernel (192 lanes) */
#define NVP 6         /* vectors for pair kernel (96 lanes >= 89) */

static short ap[1024], apR[1024];
static short a16[256];
static int C[256];
static int a[N];
static int deltas[192];
static int pdeltas[96];
static long long bestE;
static int bestSeq[N];
static int tabuUntil[M];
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
  memset(ap,0,sizeof(ap)); memset(apR,0,sizeof(apR)); memset(a16,0,sizeof(a16));
  for(int i=0;i<N;i++){ ap[N+i]=(short)a[i]; apR[N+i]=(short)a[N-1-i]; a16[i]=(short)a[i]; }
}

static inline void computeDeltas(void){
  __m256i acc16[NV], A32[2*NV];
  for(int v=0;v<NV;v++) acc16[v]=_mm256_setzero_si256();
  for(int v=0;v<2*NV;v++) A32[v]=_mm256_setzero_si256();
  const __m256i *pa=(const __m256i*)a16;
  for(int k=1;k<N;k++){
    __m256i ck=_mm256_set1_epi16((short)C[k]);
    const short *lo=ap+N-k, *hi=ap+N+k;
    for(int v=0;v<NV;v++){
      __m256i s=_mm256_add_epi16(_mm256_loadu_si256((const __m256i*)(lo+16*v)),
                                 _mm256_loadu_si256((const __m256i*)(hi+16*v)));
      __m256i t=_mm256_mullo_epi16(s,pa[v]);
      __m256i tt=_mm256_mullo_epi16(t,t);
      __m256i term=_mm256_slli_epi16(_mm256_sub_epi16(tt,_mm256_mullo_epi16(ck,t)),2);
      acc16[v]=_mm256_add_epi16(acc16[v],term);
    }
    if((k&15)==15){
      for(int v=0;v<NV;v++){
        A32[2*v]  =_mm256_add_epi32(A32[2*v],  _mm256_cvtepi16_epi32(_mm256_castsi256_si128(acc16[v])));
        A32[2*v+1]=_mm256_add_epi32(A32[2*v+1],_mm256_cvtepi16_epi32(_mm256_extracti128_si256(acc16[v],1)));
        acc16[v]=_mm256_setzero_si256();
      }
    }
  }
  for(int v=0;v<NV;v++){
    A32[2*v]  =_mm256_add_epi32(A32[2*v],  _mm256_cvtepi16_epi32(_mm256_castsi256_si128(acc16[v])));
    A32[2*v+1]=_mm256_add_epi32(A32[2*v+1],_mm256_cvtepi16_epi32(_mm256_extracti128_si256(acc16[v],1)));
  }
  for(int v=0;v<2*NV;v++) _mm256_storeu_si256((__m256i*)(deltas+8*v),A32[v]);
}

/* P[i] = sum_k s_k(i)*s_k(177-i)  for i=0..88 */
static inline void computePairCross(void){
  __m256i acc[NVP];
  for(int v=0;v<NVP;v++) acc[v]=_mm256_setzero_si256();
  for(int k=1;k<N;k++){
    const short *lo=ap+N-k, *hi=ap+N+k;
    const short *lo2=apR+N-k, *hi2=apR+N+k;
    for(int v=0;v<NVP;v++){
      __m256i s1=_mm256_add_epi16(_mm256_loadu_si256((const __m256i*)(lo+16*v)),
                                  _mm256_loadu_si256((const __m256i*)(hi+16*v)));
      __m256i s2=_mm256_add_epi16(_mm256_loadu_si256((const __m256i*)(lo2+16*v)),
                                  _mm256_loadu_si256((const __m256i*)(hi2+16*v)));
      acc[v]=_mm256_add_epi16(acc[v],_mm256_mullo_epi16(s1,s2));
    }
  }
  for(int v=0;v<NVP;v++)
    _mm256_storeu_si256((__m256i*)(pdeltas+8*v),_mm256_cvtepi16_epi32(_mm256_castsi256_si128(acc[v]))); /* only lower 8 of each */
  /* need 89 entries: store full 16 per vector into temp */
}

static int Pfull[96];
static inline void computePairCross2(void){
  __m256i acc[NVP];
  for(int v=0;v<NVP;v++) acc[v]=_mm256_setzero_si256();
  for(int k=1;k<N;k++){
    const short *lo=ap+N-k, *hi=ap+N+k;
    const short *lo2=apR+N-k, *hi2=apR+N+k;
    for(int v=0;v<NVP;v++){
      __m256i s1=_mm256_add_epi16(_mm256_loadu_si256((const __m256i*)(lo+16*v)),
                                  _mm256_loadu_si256((const __m256i*)(hi+16*v)));
      __m256i s2=_mm256_add_epi16(_mm256_loadu_si256((const __m256i*)(lo2+16*v)),
                                  _mm256_loadu_si256((const __m256i*)(hi2+16*v)));
      acc[v]=_mm256_add_epi16(acc[v],_mm256_mullo_epi16(s1,s2));
    }
  }
  for(int v=0;v<NVP;v++){
    __m256i w=_mm256_cvtepi16_epi32(_mm256_castsi256_si128(acc[v]));
    __m256i w2=_mm256_cvtepi16_epi32(_mm256_extracti128_si256(acc[v],1));
    _mm256_storeu_si256((__m256i*)(Pfull+8*(2*v)),w);
    _mm256_storeu_si256((__m256i*)(Pfull+8*(2*v+1)),w2);
  }
}

static inline void applyFlip(int j){
  int aj=a[j];
  for(int k=1;k<N;k++){
    int s=0; if(j-k>=0)s+=a[j-k]; if(j+k<N)s+=a[j+k];
    C[k]+=-2*aj*s;
  }
  a[j]=-aj;
  ap[N+j]=(short)a[j]; a16[j]=(short)a[j]; apR[N+(N-1-j)]=(short)a[j];
}

static void pairDeltas(void){
  computeDeltas();
  computePairCross2();
  for(int i=0;i<M;i++){
    int j=N-1-i;
    int m=j-i;              /* = N-1-2i, odd */
    int ai=a[i], aj=a[j];
    int c=4*ai*aj;
    int p1m=-2*ai*( (i-m>=0?a[i-m]:0) + (i+m<N?a[i+m]:0) );
    int p2m=-2*aj*( (j-m>=0?a[j-m]:0) + (j+m<N?a[j+m]:0) );
    long long d = (long long)deltas[i]+deltas[j]
                + 8LL*ai*aj*Pfull[i]
                + 2LL*c*C[m]
                + 2LL*c*(p1m+p2m)
                + 16;
    pdeltas[i]=(int)d;
  }
}

static void tabu_run(double tlim,int tenLo,int tenHi,int stag,const char *path){
  long long e=calcE(); syncBufs();
#ifdef DEBUGCHK
  { int bad=0; for(int k=2;k<N;k+=2) if(C[k]!=0) bad++;
    fprintf(stderr,"evenCnonzero=%d\n",bad);
    pairDeltas();
    for(int i=0;i<M;i++){ int j=N-1-i; long long e0=e;
      a[i]=-a[i]; a[j]=-a[j]; long long e1=calcE(); a[i]=-a[i]; a[j]=-a[j];
      long long e2=calcE(); (void)e2;
      if(e1-e0!=pdeltas[i]){ printf("MISMATCH pair %d: got %d true %lld\n",i,pdeltas[i],e1-e0); }
    }
    fprintf(stderr,"check done\n");
    exit(0);
  }
#endif
  memcpy(bestSeq,a,sizeof(a)); bestE=e;
  int bl_seq[N]; memcpy(bl_seq,a,sizeof(a)); long long bl=e;
  memset(tabuUntil,0,sizeof(tabuUntil));
  int lastImp=0; long long iters=0;
  for(long long iter=0;;iter++){
    if((iter&255)==0 && elapsed()>tlim) break;
    iters=iter;
    pairDeltas();
    int bi=-1,bia=-1; long long bd=0,bda=0;
    for(int i=0;i<M;i++){
      long long d=pdeltas[i];
      if(bia<0||d<bda){bda=d;bia=i;}
      if(tabuUntil[i]<=iter || e+d<bl){ if(bi<0||d<bd){bd=d;bi=i;} }
    }
    int i=(bi>=0)?bi:bia; long long d=(bi>=0)?bd:bda;
    applyFlip(i); applyFlip(N-1-i);
    e+=d;
    tabuUntil[i]=(int)(iter+tenLo+rndi(tenHi-tenLo+1));
    if(e<bl){bl=e; memcpy(bl_seq,a,sizeof(a)); lastImp=(int)iter;}
    if(e<bestE){bestE=e; memcpy(bestSeq,a,sizeof(a)); savebest(path);}
    if((int)iter-lastImp>stag){
      if((rnd()&7)==0){
        for(int t=0;t<M;t++) a[t]=(rnd()&1)?1:-1;
        for(int t=0;t<M;t++) a[N-1-t]=(short)(((t&1)?1:-1)*a[t]);
      } else {
        memcpy(a,bl_seq,sizeof(a));
        int p=2+rndi(M/8);
        for(int t=0;t<p;t++){int q=rndi(M); a[q]=-a[q]; a[N-1-q]=-a[N-1-q];}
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
  int tenLo=(argc>3)?atoi(argv[3]):2;
  int tenHi=(argc>4)?atoi(argv[4]):6;
  int stag=(argc>5)?atoi(argv[5]):10000;
  const char*path=(argc>6)?argv[6]:"/work/best.txt";
  rs^=(unsigned long long)seed*0x9E3779B97F4A7C15ULL+12345ULL;
  for(int i=0;i<10;i++) rnd();
  tstart=elapsed();
  for(int t=0;t<M;t++){ a[t]=(rnd()&1)?1:-1; a[N-1-t]=((t&1)?1:-1)*a[t]; }
  tabu_run(tlim,tenLo,tenHi,stag,path);
  /* sanity: check odd/even correlations */
  int bad=0; for(int k=2;k<N;k+=2) if(C[k]!=0) bad++;
  fprintf(stderr,"evenCnonzero=%d\n",bad);
  printf("best E=%lld score=%lld\n",bestE,15842000000LL/bestE);
  return 0;
}
