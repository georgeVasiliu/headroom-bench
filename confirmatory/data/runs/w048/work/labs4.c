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
static int32_t d1[MAXN+64];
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
  FILE*f=fopen(outpath,"w"); if(!f) return;
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static inline void flushacc(__m256i acc, int32_t* d, int pb){
  __m128i lo=_mm256_castsi256_si128(acc), hi=_mm256_extracti128_si256(acc,1);
  __m256i dl=_mm256_cvtepi16_epi32(lo), dh=_mm256_cvtepi16_epi32(hi);
  __m256i c0=_mm256_loadu_si256((__m256i*)(d+pb));
  __m256i c1=_mm256_loadu_si256((__m256i*)(d+pb+8));
  _mm256_storeu_si256((__m256i*)(d+pb), _mm256_add_epi32(c0,dl));
  _mm256_storeu_si256((__m256i*)(d+pb+8), _mm256_add_epi32(c1,dh));
}
static void scan1(void){
  int32_t*d=d32;
  for(int p=0;p<W+16;p++) d[p]=0;
  const int16_t*DNbase=DN+(N-1);
  for(int pb=0;pb<W;pb+=16){
    __m256i ap=_mm256_loadu_si256((const __m256i*)(A+pb));
    __m256i acc=_mm256_setzero_si256(); int cnt=0;
    for(int k=1;k<N;k++){
      __m256i ck=_mm256_set1_epi16((short)C[k]);
      __m256i t1=_mm256_loadu_si256((const __m256i*)(UP+pb+k));
      __m256i t2=_mm256_loadu_si256((const __m256i*)(DNbase+pb-k));
      __m256i t=_mm256_add_epi16(t1,t2);
      __m256i diff=_mm256_sub_epi16(t,_mm256_mullo_epi16(ap,ck));
      acc=_mm256_add_epi16(acc,_mm256_mullo_epi16(t,diff));
      if(++cnt==64){ flushacc(acc,d,pb); acc=_mm256_setzero_si256(); cnt=0; }
    }
    if(cnt) flushacc(acc,d,pb);
  }
  for(int p=0;p<N;p++) d[p]*=4;
}
static inline void flipUpdate(int p){
  int ap=A[p]; int kmax=N-1;
  int m = p < kmax-p ? p : kmax-p; int K=kmax-m;
  for(int k=1;k<=m;k++){ int t=A[p+k]+A[p-k]; C[k]-=2*ap*t; }
  if(p>m){ for(int k=m+1;k<=K;k++){ int t=A[p-k]; C[k]-=2*ap*t; } }
  else { for(int k=m+1;k<=K;k++){ int t=A[p+k]; C[k]-=2*ap*t; } }
  A[p]=-ap; UP[p]=-ap; DN[N-1+p]=-ap;
}
static void descent1(void){
  while(1){
    scan1();
    int bp=-1,bd=0;
    for(int p=0;p<N;p++) if(d32[p]<bd){ bd=d32[p]; bp=p; }
    if(bp<0) return;
    E+=bd; flipUpdate(bp);
  }
}
static int32_t best2(int*oi,int*oj){
  memcpy(d1,d32,sizeof(int32_t)*N);
  int32_t best=0; *oi=-1; *oj=-1;
  for(int i=0;i<N;i++){
    int32_t di=d1[i];
    flipUpdate(i); scan1();
    for(int j=0;j<N;j++){ if(j==i) continue; int32_t tot=di+d32[j]; if(tot<best){ best=tot; *oi=i; *oj=j; } }
    flipUpdate(i);
  }
  return best;
}
static int32_t best3(int*oi,int*oj,int*ok){
  memcpy(d1,d32,sizeof(int32_t)*N);
  int32_t best=0; *oi=-1;*oj=-1;*ok=-1;
  int32_t d2v[MAXN+64];
  for(int i=0;i<N;i++){
    int32_t di=d1[i];
    flipUpdate(i); scan1();
    memcpy(d2v,d32,sizeof(int32_t)*N);
    for(int j=0;j<N;j++){
      if(j==i) continue;
      int32_t dj=d2v[j];
      flipUpdate(j); scan1();
      for(int k=0;k<N;k++){ if(k==i||k==j) continue; int32_t tot=di+dj+d32[k]; if(tot<best){ best=tot;*oi=i;*oj=j;*ok=k; } }
      flipUpdate(j);
    }
    flipUpdate(i);
  }
  return best;
}
static void applySet(int*idx,int cnt){
  for(int t=0;t<cnt;t++){
    scan1();
    int p=idx[t];
    E+=d32[p];
    flipUpdate(p);
  }
}
int main(int argc,char**argv){
  if(argc<7){ fprintf(stderr,"usage: n seed tlim K out initfile [kick]\n"); return 1; }
  N=atoi(argv[1]); rs=(uint64_t)strtoull(argv[2],0,10); double tlim=atof(argv[3]);
  int K=atoi(argv[4]); outpath=argv[5];
  int kick = (argc>7)? atoi(argv[7]) : 6;
  W=((N+15)/16)*16;
  double t0=now();
  int16_t cur[MAXN+64];
  FILE*f=fopen(argv[6],"r");
  if(!f){ fprintf(stderr,"no init\n"); return 1; }
  { int i=0,c; while((c=fgetc(f))!=EOF && i<N){ if(c=='+') cur[i++]=1; else if(c=='-') cur[i++]=-1; } fclose(f); if(i!=N){fprintf(stderr,"bad init\n");return 1;} }
  loadseq(cur);
  bestE=E; memcpy(bestA,A,sizeof(int16_t)*N); saveBest();
  fprintf(stderr,"start E %ld\n",(long)E);
  long long iters=0; long long sinceimp=0; long long improves=0;
  while(now()-t0<tlim){
    descent1();
    if(E<bestE){ bestE=E; memcpy(bestA,A,sizeof(int16_t)*N); saveBest(); sinceimp=0; improves++;
      fprintf(stderr,"E %ld t %.2f it %lld\n",(long)bestE,now()-t0,iters); }
    else sinceimp++;
    iters++;
    int idx[8]; int cnt=0;
    int32_t d=0;
    if(sinceimp>40){
      cnt=kick; for(int t=0;t<cnt;t++) idx[t]=(int)(rnd()%N);
      sinceimp=0;
      applySet(idx,cnt);
      continue;
    }
    if(K==2){ int i,j; d=best2(&i,&j); idx[0]=i;idx[1]=j;cnt=2; }
    else { int i,j,k; d=best3(&i,&j,&k); idx[0]=i;idx[1]=j;idx[2]=k;cnt=3; }
    if(idx[0]<0) continue;
    applySet(idx,cnt);
  }
  fprintf(stderr,"final bestE %ld iters %lld improves %lld\n",(long)bestE,iters,improves);
  return 0;
}
