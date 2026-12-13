#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 178
#define TBL (1<<22)
#define TBLMASK (TBL-1)

static int a[N];
static int P[3*N];
static int C[N];
static long E;
static long bestE=1L<<60;
static int bestA[N];
static uint64_t rs=88172645463325252ULL;
static const char *outfile="best_seq.txt";

static uint64_t Z[N];
static uint32_t *stamp; static uint64_t *keys; static uint32_t curstamp=1;

static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int k){ return (int)(rnd()%(uint64_t)k); }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void save_best(void){
  FILE*f=fopen(outfile,"w"); if(!f) return;
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static void sync_pad(void){ memset(P,0,sizeof(P)); for(int i=0;i<N;i++) P[N+i]=a[i]; }

static void recompute(void){
  E=0;
  for(int k=1;k<N;k++){ long c=0; for(int i=0;i<N-k;i++) c+=(long)a[i]*a[i+k]; C[k]=(int)c; E+=c*c; }
}

static void compute_deltas(long *delta){
  for(int j=0;j<N;j++) delta[j]=0;
  const int *base=P+N;
  for(int k=1;k<N;k++){
    int c=C[k];
    const int *m=base-k, *p=base+k;
    for(int j=0;j<N;j++){
      int s=m[j]+p[j];
      delta[j] += 4*s*s - 4*base[j]*s*c;
    }
  }
}

static void apply_flip(int j){
  int aj=a[j];
  const int *m=P+N+j;
  for(int k=1;k<N;k++){
    int s=m[-k]+m[k];
    if(s){ int dc=-2*aj*s; E += 2L*C[k]*dc + (long)dc*dc; C[k]+=dc; }
  }
  a[j]=-aj; P[N+j]=a[j];
}

static inline int lookup(uint64_t h){
  uint32_t idx=(uint32_t)((h*0x9E3779B97F4A7C15ULL)>>42);
  for(;;){
    if(stamp[idx]!=curstamp) return 0;
    if(keys[idx]==h) return 1;
    idx=(idx+1)&TBLMASK;
  }
}
static inline void insert(uint64_t h){
  uint32_t idx=(uint32_t)((h*0x9E3779B97F4A7C15ULL)>>42);
  for(;;){
    if(stamp[idx]!=curstamp){ stamp[idx]=curstamp; keys[idx]=h; return; }
    if(keys[idx]==h) return;
    idx=(idx+1)&TBLMASK;
  }
}

int main(int argc,char**argv){
  rs = argc>1? (uint64_t)strtoull(argv[1],0,10)*2654435761ULL+12345 : 12345;
  double secs = argc>2?atof(argv[2]):10.0;
  long stall = argc>3?atol(argv[3]):100000;
  if(argc>4) outfile=argv[4];
  stamp=calloc(TBL,sizeof(uint32_t)); keys=malloc(sizeof(uint64_t)*TBL);
  long *delta=malloc(sizeof(long)*N);
  for(int i=0;i<N;i++){ Z[i]=rnd(); }
  double t0=now();
  int restarts=0; long totalit=0;
  while(now()-t0<secs){
    curstamp++;
    if(curstamp==0){ memset(stamp,0,sizeof(uint32_t)*TBL); curstamp=1; }
    for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
    sync_pad(); recompute();
    uint64_t h=0; for(int i=0;i<N;i++) if(a[i]>0) h^=Z[i];
    insert(h);
    int lastImp=0;
    int it;
    for(it=1;it<stall;it++){
      compute_deltas(delta);
      int bj=-1; long bd=0; int ties=0;
      for(int j=0;j<N;j++){
        if(lookup(h^Z[j])) continue;
        if(bj<0||delta[j]<bd){ bj=j; bd=delta[j]; ties=1; }
        else if(delta[j]==bd){ ties++; if(rndint(ties)==0) bj=j; }
      }
      if(bj<0) break;
      apply_flip(bj); h^=Z[bj];
      insert(h);
      if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(a)); save_best(); lastImp=it;
        printf("saw E=%ld restart=%d iter=%d t=%.1f\n",bestE,restarts,it,now()-t0); fflush(stdout); }
      if(it-lastImp>stall/4) break;
    }
    totalit+=it;
    restarts++;
  }
  printf("DONE best E=%ld restarts=%d iters=%ld rate=%.0f\n",bestE,restarts,totalit,totalit/(now()-t0));
  return 0;
}
