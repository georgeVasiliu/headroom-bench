#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <immintrin.h>

#define N 178
#define NV 12
#define POP 12

static short ap[1024], a16[256];
static int C[256], a[N], deltas[192];
static long long bestE;
static int bestSeq[N];
static int tabuUntil[N];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static inline int rndi(int m){return (int)(rnd()%(unsigned)m);}
static double tstart;
static inline double elapsed(void){return (double)clock()/CLOCKS_PER_SEC;}

static void savebest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++) fputc(bestSeq[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static long long calcE(void){
  long long e=0;
  for(int k=1;k<N;k++){ int x=0; for(int i=0;i<N-k;i++) x+=a[i]*a[i+k]; C[k]=x; e+=(long long)x*x; }
  return e;
}
static void syncBufs(void){
  memset(ap,0,sizeof(ap)); memset(a16,0,sizeof(a16));
  for(int i=0;i<N;i++){ ap[N+i]=(short)a[i]; a16[i]=(short)a[i]; }
}
static inline void computeDeltas(void){
  __m256i acc16[NV],A32[2*NV];
  for(int v=0;v<NV;v++) acc16[v]=_mm256_setzero_si256();
  for(int v=0;v<2*NV;v++) A32[v]=_mm256_setzero_si256();
  const __m256i *pa=(const __m256i*)a16;
  for(int k=1;k<N;k++){
    __m256i ck=_mm256_set1_epi16((short)C[k]);
    const short *lo=ap+N-k,*hi=ap+N+k;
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
static inline void applyFlip(int j){
  int aj=a[j];
  for(int k=1;k<N;k++){
    int s=0; if(j-k>=0)s+=a[j-k]; if(j+k<N)s+=a[j+k];
    C[k]+=-2*aj*s;
  }
  a[j]=-aj; ap[N+j]=(short)a[j]; a16[j]=(short)a[j];
}

static const char *gpath;
static void noteBest(long long e){
  if(e<bestE){bestE=e; memcpy(bestSeq,a,sizeof(a)); savebest(gpath);}
}

static long long tabuImprove(int *seq,long long e0,int stag,int tenLo,int tenHi,int *out){
  memcpy(a,seq,sizeof(int)*N);
  long long e=e0; calcE(); syncBufs();
  int bl_seq[N]; memcpy(bl_seq,a,sizeof(a)); long long bl=e;
  memset(tabuUntil,0,sizeof(tabuUntil));
  int lastImp=0;
  for(long long iter=0;;iter++){
    computeDeltas();
    int bi=-1,bia=-1; long long bd=0,bda=0;
    for(int i=0;i<N;i++){
      long long d=deltas[i];
      if(bia<0||d<bda){bda=d;bia=i;}
      if(tabuUntil[i]<=iter||e+d<bl){ if(bi<0||d<bd){bd=d;bi=i;} }
    }
    int j=(bi>=0)?bi:bia; long long d=(bi>=0)?bd:bda;
    applyFlip(j); e+=d;
    tabuUntil[j]=(int)(iter+tenLo+rndi(tenHi-tenLo+1));
    if(e<bl){bl=e; memcpy(bl_seq,a,sizeof(a)); lastImp=(int)iter; if(e<bestE){bestE=e;memcpy(bestSeq,a,sizeof(a));savebest(gpath);} }
    if((int)iter-lastImp>stag) break;
  }
  memcpy(out,bl_seq,sizeof(int)*N);
  return bl;
}

static int pop[POP][N];
static long long popE[POP];
static int psize=0;

static void popInsert(int *s,long long e){
  for(int i=0;i<psize;i++){
    if(popE[i]==e && memcmp(pop[i],s,sizeof(int)*N)==0) return;
  }
  if(psize<POP){
    memcpy(pop[psize],s,sizeof(int)*N); popE[psize]=e; psize++;
    return;
  }
  int w=0; for(int i=1;i<POP;i++) if(popE[i]>popE[w]) w=i;
  if(e<popE[w]){ memcpy(pop[w],s,sizeof(int)*N); popE[w]=e; }
}

int main(int argc,char**argv){
  double tlim=(argc>1)?atof(argv[1]):10.0;
  int seed=(argc>2)?atoi(argv[2]):12345;
  int tenLo=(argc>3)?atoi(argv[3]):3;
  int tenHi=(argc>4)?atoi(argv[4]):7;
  int stag=(argc>5)?atoi(argv[5]):5000;
  gpath=(argc>6)?argv[6]:"/work/best.txt";
  rs^=(unsigned long long)seed*0x9E3779B97F4A7C15ULL+12345ULL;
  for(int i=0;i<10;i++) rnd();
  tstart=elapsed();
  bestE=1LL<<60;
  int tmp[N];
  long long children=0;
  /* init population */
  for(int p=0;p<POP;p++){
    for(int i=0;i<N;i++) tmp[i]=(rnd()&1)?1:-1;
    memcpy(a,tmp,sizeof(a)); long long e=calcE();
    long long r=tabuImprove(tmp,e,stag,tenLo,tenHi,tmp);
    popInsert(tmp,r);
    if(elapsed()>tlim) break;
  }
  while(elapsed()<tlim){
    int p1=rndi(psize),p2=rndi(psize);
    while(p2==p1&&psize>1) p2=rndi(psize);
    int child[N];
    /* align: possibly negate parent2 */
    int agree=0; for(int i=0;i<N;i++) agree += (pop[p1][i]==pop[p2][i]);
    int sgn = (agree*2<N)? -1:1;
    int mode = rndi(3);
    if(mode==0){ /* uniform */
      for(int i=0;i<N;i++) child[i]=(rnd()&1)? pop[p1][i] : sgn*pop[p2][i];
    } else if(mode==1){ /* two-point */
      int c1=rndi(N),c2=rndi(N); if(c1>c2){int t=c1;c1=c2;c2=t;}
      for(int i=0;i<N;i++) child[i]= (i>=c1&&i<c2)? sgn*pop[p2][i] : pop[p1][i];
    } else { /* block-uniform */
      int take=0;
      for(int i=0;i<N;i++){ if((i&7)==0) take=rnd()&1; child[i]= take? sgn*pop[p2][i]:pop[p1][i]; }
    }
    /* small mutation */
    int nm=1+rndi(3);
    for(int t=0;t<nm;t++){int q=rndi(N); child[q]=-child[q];}
    memcpy(a,child,sizeof(a)); long long e=calcE();
    long long r=tabuImprove(child,e,stag,tenLo,tenHi,child);
    popInsert(child,r);
    children++;
    if((children&63)==0 && (rnd()&3)==0){ /* random immigrant sometimes */
      for(int i=0;i<N;i++) child[i]=(rnd()&1)?1:-1;
      memcpy(a,child,sizeof(a)); long long e2=calcE();
      long long r2=tabuImprove(child,e2,stag,tenLo,tenHi,child);
      popInsert(child,r2); children++;
    }
  }
  fprintf(stderr,"children=%lld\n",children);
  printf("best E=%lld score=%lld\n",bestE,15842000000LL/bestE);
  return 0;
}
