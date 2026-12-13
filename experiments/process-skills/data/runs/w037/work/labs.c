#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define N 178
#define M (N/2)

static int a[N];
static int P[3*N];        /* padded: P[N+i]=a[i] */
static int C[N];
static long E;
static long bestE;
static int bestA[N];
static uint64_t rs = 88172645463325252ULL;
static const char *outfile = "best_seq.txt";

static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int k){ return (int)(rnd() % (uint64_t)k); }

static double now(void){
  struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
  return ts.tv_sec + 1e-9*ts.tv_nsec;
}

static void save_best(void){
  FILE *f=fopen(outfile,"w");
  if(!f) return;
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
}

static void sync_pad(void){
  memset(P,0,sizeof(P));
  for(int i=0;i<N;i++) P[N+i]=a[i];
}

static void recompute(void){
  E=0;
  for(int k=1;k<N;k++){
    long c=0;
    for(int i=0;i<N-k;i++) c+=(long)a[i]*a[i+k];
    C[k]=(int)c; E+=c*c;
  }
}

/* ---------- full single-bit search ---------- */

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
  const int *m=P+N+j, *pp=m;
  for(int k=1;k<N;k++){
    int s=m[-k]+m[k];
    if(s){
      int dc=-2*aj*s;
      E += 2L*C[k]*dc + (long)dc*dc; C[k]+=dc;
    }
  }
  (void)pp;
  a[j]=-aj; P[N+j]=a[j];
}

/* ---------- skew-symmetric pair search (only even k matter) ---------- */

static void set_skew_from_free(void){
  for(int p=0;p<M;p++) a[N-1-p] = ((p+1)&1) ? -a[p] : a[p];
}

static inline void pair_dc(int p,int k,int ap,int am,int *out){
  int s = ap*(P[N+p+k]+P[N+p-k]) + am*(P[N+N-1-p+k]+P[N+N-1-p-k]);
  if(k==N-1-2*p) s -= 2*ap*am;
  *out = -2*s;
}

static void skew_deltas(long *delta){
  for(int p=0;p<M;p++) delta[p]=0;
  for(int p=0;p<M;p++){
    int ap=a[p], am=a[N-1-p];
    long tot=0;
    for(int k=2;k<N;k+=2){
      int dc; pair_dc(p,k,ap,am,&dc);
      int c=C[k];
      tot += 2L*c*dc + (long)dc*dc;
    }
    delta[p]=tot;
  }
}

static void apply_pair_flip(int p){
  int m=N-1-p;
  int ap=a[p], am=a[m];
  for(int k=2;k<N;k+=2){
    int dc; pair_dc(p,k,ap,am,&dc);
    if(dc){ E += 2L*C[k]*dc + (long)dc*dc; C[k]+=dc; }
  }
  a[p]=-ap; a[m]=-am; P[N+p]=a[p]; P[N+m]=a[m];
}

/* ---------- drivers ---------- */

static void tabu_full(double tlimit,int tmin,int tmax,long stallLimit){
  long *delta=malloc(sizeof(long)*N);
  int *tabu=malloc(sizeof(int)*N);
  int restarts=0;
  double t0=now();
  while(now()-t0 < tlimit){
    for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
    sync_pad(); recompute();
    memset(tabu,0,sizeof(int)*N);
    int lastImp=0;
    for(int it=1; it<5000000; it++){
      compute_deltas(delta);
      int bj=-1; long bd=0; int ties=0;
      for(int j=0;j<N;j++){
        int istab = tabu[j]>it;
        long nd=E+delta[j];
        if(istab && nd>=bestE) continue;
        if(bj<0 || delta[j]<bd){ bj=j; bd=delta[j]; ties=1; }
        else if(delta[j]==bd){ ties++; if(rndint(ties)==0) bj=j; }
      }
      if(bj<0) break;
      apply_flip(bj);
      tabu[bj]=it+tmin+rndint(tmax-tmin+1);
      if(E<bestE){
        bestE=E; memcpy(bestA,a,sizeof(a)); save_best(); lastImp=it;
        printf("full E=%ld restart=%d iter=%d t=%.1f\n",bestE,restarts,it,now()-t0); fflush(stdout);
      }
      if(it-lastImp>stallLimit) break;
    }
    restarts++;
  }
  free(delta); free(tabu);
}

static void tabu_skew(double tlimit,int tmin,int tmax,long stallLimit){
  long *delta=malloc(sizeof(long)*M);
  int *tabu=malloc(sizeof(int)*M);
  int restarts=0;
  double t0=now();
  while(now()-t0 < tlimit){
    for(int p=0;p<M;p++) a[p]=(rnd()&1)?1:-1;
    set_skew_from_free(); sync_pad(); recompute();
    memset(tabu,0,sizeof(int)*M);
    int lastImp=0;
    for(int it=1; it<5000000; it++){
      skew_deltas(delta);
      int bj=-1; long bd=0; int ties=0;
      for(int p=0;p<M;p++){
        int istab = tabu[p]>it;
        long nd=E+delta[p];
        if(istab && nd>=bestE) continue;
        if(bj<0 || delta[p]<bd){ bj=p; bd=delta[p]; ties=1; }
        else if(delta[p]==bd){ ties++; if(rndint(ties)==0) bj=p; }
      }
      if(bj<0) break;
      apply_pair_flip(bj);
      tabu[bj]=it+tmin+rndint(tmax-tmin+1);
      if(E<bestE){
        bestE=E; memcpy(bestA,a,sizeof(a)); save_best(); lastImp=it;
        printf("skew E=%ld restart=%d iter=%d t=%.1f\n",bestE,restarts,it,now()-t0); fflush(stdout);
      }
      if(it-lastImp>stallLimit) break;
    }
    restarts++;
  }
  free(delta); free(tabu);
}

int main(int argc,char**argv){
  int mode = argc>1?atoi(argv[1]):0;
  rs = argc>2? (uint64_t)strtoull(argv[2],0,10)*2654435761ULL+12345 : 12345;
  double secs = argc>3?atof(argv[3]):10.0;
  int tmin = argc>4?atoi(argv[4]):5;
  int tmax = argc>5?atoi(argv[5]):15;
  if(argc>6) outfile=argv[6];
  long stall = argc>7?atol(argv[7]):20000;
  bestE = 1L<<60;
  if(argc>8){
    FILE*f=fopen(argv[8],"r");
    if(f){
      static char buf[100000];
      size_t n=fread(buf,1,sizeof(buf)-1,f); fclose(f);
      int idx=0;
      for(size_t i=0;i<n && idx<N;i++){ if(buf[i]=='+') bestA[idx++]=1; else if(buf[i]=='-') bestA[idx++]=-1; }
      if(idx==N){
        memcpy(a,bestA,sizeof(a)); sync_pad(); recompute(); bestE=E;
        printf("loaded init E=%ld\n",E); fflush(stdout);
      }
    }
  }
  if(mode==0) tabu_full(secs,tmin,tmax,stall);
  else tabu_skew(secs,tmin,tmax,stall);
  printf("DONE best E=%ld\n",bestE);
  return 0;
}
