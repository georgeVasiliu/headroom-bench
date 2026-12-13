#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <math.h>

#define N 178
#define TBL (1<<22)
#define TBLMASK (TBL-1)

static int a[N];
static int P[3*N];
static int C[N];
static int R[N];
static int Q[N];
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
  for(int j=0;j<N;j++){
    int mj = j < N-1-j ? j : N-1-j;
    int r=0;
    for(int k=1;k<=mj;k++) r += a[j-k]*a[j+k];
    R[j]=r; Q[j]=4*(N-1+2*r);
  }
}

static inline void upd_RQ(int p,int ap){
  /* after flipping a[p] (old value ap) */
  int j;
  for(j=(p+1)/2; j<p; j++){
    R[j] += -2*ap*a[2*j-p];
    Q[j] = 4*(N-1+2*R[j]);
  }
  for(j=p+1; 2*j-p<=N-1; j++){
    R[j] += -2*ap*a[2*j-p];
    Q[j] = 4*(N-1+2*R[j]);
  }
}

static int G[N], delta[N];

static void compute_deltas(void){
  for(int j=0;j<N;j++) G[j]=0;
  const int *base=P+N;
  for(int k=1;k<=88;k++){
    int c=C[k]; if(!c) continue;
    const int *m=base-k, *p=base+k;
    for(int j=0;j<N;j++) G[j] += (m[j]+p[j])*c;
  }
  for(int k=89;k<N;k++){
    int c=C[k]; if(!c) continue;
    const int *m=base-k, *p=base+k;
    int hi=N-k;
    for(int j=0;j<hi;j++) G[j] += p[j]*c;
    for(int j=k;j<N;j++) G[j] += m[j]*c;
  }
  for(int j=0;j<N;j++) delta[j] = Q[j] - 4*a[j]*G[j];
}

static void apply_flip(int j){
  int aj=a[j];
  const int *m=P+N+j;
  for(int k=1;k<N;k++){
    int s=m[-k]+m[k];
    if(s){ int dc=-2*aj*s; E += 2L*C[k]*dc + (long)dc*dc; C[k]+=dc; }
  }
  a[j]=-aj; P[N+j]=a[j];
  upd_RQ(j,aj);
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

static int tabu[N];
static int it;

static inline void record_best(double t0,int r){
  if(E<bestE){
    bestE=E; memcpy(bestA,a,sizeof(a)); save_best();
    printf("E=%ld restart=%d t=%.1f\n",bestE,r,now()-t0); fflush(stdout);
  }
}

/* mode 0: tabu + ILS from best (kick) ; mode 1: tabu plain restarts; mode 2: SAW */
int main(int argc,char**argv){
  int mode = argc>1?atoi(argv[1]):0;
  rs = argc>2? (uint64_t)strtoull(argv[2],0,10)*2654435761ULL+12345 : 12345;
  double secs = argc>3?atof(argv[3]):10.0;
  int tmin = argc>4?atoi(argv[4]):8;
  int tmax = argc>5?atoi(argv[5]):20;
  long stall = argc>6?atol(argv[6]):20000;
  if(argc>7) outfile=argv[7];
  stamp=calloc(TBL,sizeof(uint32_t)); keys=malloc(sizeof(uint64_t)*TBL);
  for(int i=0;i<N;i++) Z[i]=rnd();
  double t0=now();
  int restarts=0; long totalit=0;
  /* init a random */
  for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
  sync_pad(); recompute();
  int haveBest=0;

  if(mode==2){
    while(now()-t0<secs){
      curstamp++;
      if(curstamp==0){ memset(stamp,0,sizeof(uint32_t)*TBL); curstamp=1; }
      if(haveBest){ memcpy(a,bestA,sizeof(a)); }
      else for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
      sync_pad(); recompute();
      uint64_t h=0; for(int i=0;i<N;i++) if(a[i]>0) h^=Z[i];
      insert(h);
      int lastImp=0,it2;
      for(it2=1;it2<stall;it2++){
        compute_deltas();
        int bj=-1,bd=0,ties=0;
        for(int j=0;j<N;j++){
          if(lookup(h^Z[j])) continue;
          if(bj<0||delta[j]<bd){bj=j;bd=delta[j];ties=1;}
          else if(delta[j]==bd){ties++; if(rndint(ties)==0) bj=j;}
        }
        if(bj<0) break;
        apply_flip(bj); h^=Z[bj]; insert(h);
        if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(a)); save_best(); haveBest=1; lastImp=it2;
          printf("E=%ld restart=%d iter=%d t=%.1f\n",bestE,restarts,it2,now()-t0); fflush(stdout); }
        if(it2-lastImp>stall/4) break;
      }
      totalit+=it2; restarts++;
    }
    printf("DONE best E=%ld restarts=%d iters=%ld rate=%.0f\n",bestE,restarts,totalit,totalit/(now()-t0));
    return 0;
  }

  if(mode==3){
    /* extremal optimisation, tau-EO */
    double tau = 1.4;
    double *w=malloc(sizeof(double)*N); double ws=0;
    for(int i=0;i<N;i++){ w[i]=pow((double)(i+1),-tau); ws+=w[i]; }
    int *ord=malloc(sizeof(int)*N);
    while(now()-t0<secs){
      if(haveBest && (restarts%2==1)){
        memcpy(a,bestA,sizeof(a));
        int kick=1+rndint(4);
        for(int q=0;q<kick;q++){ int j=rndint(N); a[j]=-a[j]; }
      } else for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
      sync_pad(); recompute();
      int lastImp=0; int it2;
      for(it2=1; it2<stall; it2++){
        compute_deltas();
        /* partial selection sort of indices by delta descending, only need top ~n */
        for(int j=0;j<N;j++) ord[j]=j;
        for(int k=0;k<N-1;k++){
          int bi=k;
          for(int j=k+1;j<N;j++) if(delta[ord[j]]>delta[ord[bi]]) bi=j;
          int t=ord[k]; ord[k]=ord[bi]; ord[bi]=t;
        }
        double r=(double)(rnd()>>11)*(1.0/9007199254740992.0)*ws;
        int pick=N-1;
        for(int k=0;k<N;k++){ r-=w[k]; if(r<=0){ pick=k; break; } }
        int bj=ord[pick];
        apply_flip(bj);
        if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(a)); save_best(); haveBest=1; lastImp=it2;
          printf("E=%ld restart=%d iter=%d t=%.1f\n",bestE,restarts,it2,now()-t0); fflush(stdout); }
        if(it2-lastImp>stall/4) break;
      }
      totalit+=it2; restarts++;
    }
    printf("DONE best E=%ld restarts=%d iters=%ld rate=%.0f\n",bestE,restarts,totalit,totalit/(now()-t0));
    return 0;
  }

  if(mode==4){
    /* ILS with elite pool */
    #define POOL 10
    static long poolE[POOL]; static int poolA[POOL][N];
    int poolN=0;
    while(now()-t0<secs){
      if(poolN>0){
        int q=rndint(poolN);
        memcpy(a,poolA[q],sizeof(a));
        int kick=2+rndint(7);
        for(int t=0;t<kick;t++){ int j=rndint(N); a[j]=-a[j]; }
      } else for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
      sync_pad(); recompute();
      memset(tabu,0,sizeof(tabu));
      int lastImp=0; int it2;
      for(it2=1; it2<5000000; it2++){
        compute_deltas();
        int bj=-1,bd=0,ties=0;
        for(int j=0;j<N;j++){
          int istab = tabu[j]>it2;
          if(istab && E+delta[j]>=bestE) continue;
          if(bj<0||delta[j]<bd){bj=j;bd=delta[j];ties=1;}
          else if(delta[j]==bd){ties++; if(rndint(ties)==0) bj=j;}
        }
        if(bj<0) break;
        apply_flip(bj);
        tabu[bj]=it2+tmin+rndint(tmax-tmin+1);
        if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(a)); save_best(); haveBest=1; lastImp=it2;
          printf("E=%ld restart=%d iter=%d t=%.1f\n",bestE,restarts,it2,now()-t0); fflush(stdout); }
        if(it2-lastImp>stall) break;
      }
      totalit+=it2; restarts++;
      if(poolN<POOL){ poolE[poolN]=E; memcpy(poolA[poolN],a,sizeof(a)); poolN++; }
      else {
        int wi=0; for(int t=1;t<POOL;t++) if(poolE[t]>poolE[wi]) wi=t;
        if(E<poolE[wi]){ poolE[wi]=E; memcpy(poolA[wi],a,sizeof(a)); }
      }
    }
    printf("DONE best E=%ld restarts=%d iters=%ld rate=%.0f\n",bestE,restarts,totalit,totalit/(now()-t0));
    return 0;
  }

  /* modes 0,1: tabu search */
  while(now()-t0<secs){
    if(mode==0 && haveBest){
      memcpy(a,bestA,sizeof(a));
      int kick = 2 + rndint(8);
      for(int q=0;q<kick;q++) a[rndint(N)] = -a[rndint(N)];
      /* note: may flip same pos twice, fine */
    } else {
      for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
    }
    sync_pad(); recompute();
    memset(tabu,0,sizeof(tabu));
    int lastImp=0;
    for(it=1; it<5000000; it++){
      compute_deltas();
      int bj=-1,bd=0,ties=0;
      for(int j=0;j<N;j++){
        int istab = tabu[j]>it;
        if(istab && E+delta[j]>=bestE) continue;
        if(bj<0||delta[j]<bd){bj=j;bd=delta[j];ties=1;}
        else if(delta[j]==bd){ties++; if(rndint(ties)==0) bj=j;}
      }
      if(bj<0) break;
      apply_flip(bj);
      tabu[bj]=it+tmin+rndint(tmax-tmin+1);
      if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(a)); save_best(); haveBest=1; lastImp=it;
        printf("E=%ld restart=%d iter=%d t=%.1f\n",bestE,restarts,it,now()-t0); fflush(stdout); }
      if(it-lastImp>stall) break;
    }
    totalit+=it; restarts++;
  }
  printf("DONE best E=%ld restarts=%d iters=%ld rate=%.0f\n",bestE,restarts,totalit,totalit/(now()-t0));
  return 0;
}
