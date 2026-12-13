#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define MAXN 512
static int N, W;
static int16_t A[MAXN+64];
static int32_t C[MAXN];
static int64_t E;
static int16_t UP[2*MAXN+128];
static int16_t DN[2*MAXN+128];
static int16_t bestA[MAXN+64];
static int64_t bestE;
static uint64_t rs;
static const char* outpath;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void loadseq(const int16_t* src){
  memset(UP,0,sizeof(UP)); memset(DN,0,sizeof(DN));
  for(int i=0;i<N;i++){ A[i]=src[i]; UP[i]=src[i]; DN[N-1+i]=src[i]; }
  for(int k=1;k<N;k++){int s=0;for(int i=0;i+k<N;i++) s+=A[i]*A[i+k]; C[k]=s;}
  E=0; for(int k=1;k<N;k++) E+=(int64_t)C[k]*C[k];
}
static void saveBest(void){
  FILE*f=fopen(outpath,"w"); if(!f) return;
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static inline int deltaScalar(int p){
  int ap=A[p]; int d=0; int kmax=N-1;
  int m = p < kmax-p ? p : kmax-p; int K=kmax-m;
  for(int k=1;k<=m;k++){ int t=A[p+k]+A[p-k]; d += 4*t*(t-ap*C[k]); }
  if(p>m){ for(int k=m+1;k<=K;k++){ int t=A[p-k]; d += 4*t*(t-ap*C[k]); } }
  else { for(int k=m+1;k<=K;k++){ int t=A[p+k]; d += 4*t*(t-ap*C[k]); } }
  return d;
}
static inline void flipUpdate(int p){
  int ap=A[p]; int kmax=N-1;
  int m = p < kmax-p ? p : kmax-p; int K=kmax-m;
  for(int k=1;k<=m;k++){ int t=A[p+k]+A[p-k]; C[k]-=2*ap*t; }
  if(p>m){ for(int k=m+1;k<=K;k++){ int t=A[p-k]; C[k]-=2*ap*t; } }
  else { for(int k=m+1;k<=K;k++){ int t=A[p+k]; C[k]-=2*ap*t; } }
  A[p]=-ap; UP[p]=-ap; DN[N-1+p]=-ap;
}
static inline void doFlip(int p){ int d=deltaScalar(p); E+=d; flipUpdate(p); }

int main(int argc,char**argv){
  if(argc<7){ fprintf(stderr,"usage: n seed tlim w out initfile [windowfrac]\n"); return 1; }
  N=atoi(argv[1]); rs=(uint64_t)strtoull(argv[2],0,10); double tlim=atof(argv[3]);
  int w=atoi(argv[4]); outpath=argv[5];
  int winfrac = (argc>7)? atoi(argv[7]) : 50;
  double t0=now();
  int16_t cur[MAXN+64];
  FILE*f=fopen(argv[6],"r");
  if(!f){ fprintf(stderr,"no init\n"); return 1; }
  { int i=0,c; while((c=fgetc(f))!=EOF && i<N){ if(c=='+') cur[i++]=1; else if(c=='-') cur[i++]=-1; } fclose(f); if(i!=N) return 1; }
  loadseq(cur);
  bestE=E; memcpy(bestA,A,sizeof(int16_t)*N); saveBest();
  fprintf(stderr,"start E %ld w=%d\n",(long)E,w);
  int fr[64]; int16_t aOrig[64];
  int32_t C_orig[MAXN];
  long long subsets=0, improves=0;
  while(now()-t0<tlim){
    /* choose subset */
    if((int)(rnd()%100) < winfrac){
      int st=(int)(rnd()%(N-w+1));
      for(int t=0;t<w;t++) fr[t]=st+t;
    } else {
      char used[MAXN+8]; memset(used,0,sizeof(used));
      for(int t=0;t<w;t++){
        int p; do { p=(int)(rnd()%N); } while(used[p]);
        used[p]=1; fr[t]=p;
      }
    }
    memcpy(C_orig,C,sizeof(int32_t)*N);
    int64_t E_orig=E;
    for(int t=0;t<w;t++) aOrig[t]=A[fr[t]];
    int64_t bestLocal=E_orig; unsigned long long bestMask=0;
    unsigned long long total=1ULL<<w;
    for(unsigned long long s=1;s<total;s++){
      int b=__builtin_ctzll(s);
      int p=fr[b];
      E+=deltaScalar(p); flipUpdate(p);
      if(E<bestLocal){ bestLocal=E; bestMask=s; }
    }
    E=E_orig; memcpy(C,C_orig,sizeof(int32_t)*N);
    for(int t=0;t<w;t++){ int p=fr[t]; A[p]=aOrig[t]; UP[p]=aOrig[t]; DN[N-1+p]=aOrig[t]; }
    subsets++;
    if(bestLocal<E_orig){
      for(int t=0;t<w;t++) if((bestMask>>t)&1) doFlip(fr[t]);
      improves++;
      if(E<bestE){ bestE=E; memcpy(bestA,A,sizeof(int16_t)*N); saveBest();
        fprintf(stderr,"E %ld t %.2f subsets %lld\n",(long)bestE,now()-t0,subsets); }
    }
  }
  fprintf(stderr,"final bestE %ld subsets %lld improves %lld\n",(long)bestE,subsets,improves);
  return 0;
}
