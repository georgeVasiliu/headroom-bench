#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>
#include <time.h>
#include <limits.h>

#ifndef N
#define N 178
#endif
#define PS (3*N+8)

static pthread_mutex_t mtx = PTHREAD_MUTEX_INITIALIZER;
static int g_best[N+2];
static long g_bestE = LONG_MAX;
static volatile int g_stop = 0;

typedef struct {
  int p[PS];       /* p[N+t] = a_t */
  int C[N+2];      /* C[k], k=1..N-1 */
  int R[2*N+4];    /* R[m], m=2..2N */
  int A[N+2];      /* A_i = sum_{t!=i} a_t C_|t-i| */
  long E;
  int best[N+2];
  long bestE;
  unsigned long long rs;
  int id;
  int tabu[N+2];
  long iters;
  int vtmp[N+2];
} St;

static inline unsigned long long rnd(St*s){
  unsigned long long x=s->rs; x^=x<<13; x^=x>>7; x^=x<<17; s->rs=x; return x;
}
static inline int rndint(St*s,int m){ return (int)(rnd(s)%(unsigned long long)m); }

static void fullRecompute(St*s){
  int* p=s->p;
  long E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=1;i<=N-k;i++) c+=p[N+i]*p[N+i+k]; s->C[k]=c; E+=(long)c*c; }
  s->E=E;
  for(int m=0;m<2*N+4;m++) s->R[m]=0;
  for(int i=1;i<=N;i++) for(int j=1;j<=N;j++) s->R[i+j]+=p[N+i]*p[N+j];
  for(int i=1;i<=N;i++){
    int a=0;
    for(int t=1;t<=N;t++) if(t!=i){ int d=t-i; if(d<0)d=-d; a+=p[N+t]*s->C[d]; }
    s->A[i]=a;
  }
}

static inline int dE_i(St*s,int i){
  return 4*((N-2)+s->R[2*i] - s->p[N+i]*s->A[i]);
}

static inline int pairDelta(St*s,int i,int j){
  int ai=s->p[N+i], aj=s->p[N+j];
  int m=i-j; if(m<0) m=-m;
  int dCim = -2*ai*(s->p[N+i+m]+s->p[N+i-m]);
  int dCjm = -2*aj*(s->p[N+j+m]+s->p[N+j-m]);
  return dE_i(s,i)+dE_i(s,j)+8*ai*aj*(2*s->C[m]+s->R[i+j]+dCim+dCjm);
}

static void saveGlobal(St*s){
  pthread_mutex_lock(&mtx);
  if(s->bestE < g_bestE){
    g_bestE = s->bestE;
    memcpy(g_best, s->best, sizeof(g_best));
    FILE*f=fopen("/work/best.txt","w");
    for(int i=1;i<=N;i++) fputc(g_best[i]>0?'+':'-', f);
    fputc('\n',f); fclose(f);
  }
  pthread_mutex_unlock(&mtx);
}


static inline void applyFlip(St*s,int j){
  int* p=s->p;
  int* C=s->C; int* R=s->R; int* A=s->A;
  int aj=p[N+j];
  for(int k=1;k<N;k++) s->vtmp[k]=p[N+j+k]+p[N+j-k];
  /* update A */
  int Aj = A[j] - 2*aj*((N-2)+R[2*j]);
  for(int i=1;i<=N;i++){
    if(i==j) continue;
    int m=i-j; if(m<0) m=-m;
    A[i] += -4*aj*C[m] - 2*aj*R[i+j] + 4*p[N+i] + 4*s->vtmp[m];
  }
  A[j]=Aj;
  /* update C */
  for(int k=1;k<N;k++) C[k] -= 2*aj*s->vtmp[k];
  /* update R */
  for(int m=2;m<=2*N;m++){
    if(m!=2*j){ int t=m-j; if(t>=1&&t<=N) R[m]-=4*aj*p[N+t]; }
  }
  p[N+j]=-aj;
}

static int P_TTLO=6, P_TTHI=12, P_MAXNOIMP=30000, P_RESTARTMODE=0;
static void* worker(void*arg){
  St* s = (St*)arg;
  int tt_lo = P_TTLO;
  int tt_hi = P_TTHI;
  int maxNoImp = P_MAXNOIMP;
  long iter=0, lastImp=0;
  int* p=s->p;
  for(int i=0;i<PS;i++) p[i]=0;
  for(int i=1;i<=N;i++) p[N+i] = (rnd(s)&1)?1:-1;
  fullRecompute(s);
  memcpy(s->best,p+N+1,sizeof(s->best)); s->bestE=s->E;
  saveGlobal(s);
  for(int i=0;i<=N+1;i++) s->tabu[i]=0;
  while(!g_stop){
    int bi=-1, bd=INT_MAX;
    for(int i=1;i<=N;i++){
      int d=dE_i(s,i);
      if(s->tabu[i] > iter && !(s->E+d < s->bestE)) continue;
      if(d<bd){ bd=d; bi=i; } else if(d==bd && (rnd(s)&1)){ bi=i; }
    }
    if(bi<0){ bi=1+rndint(s,N); bd=dE_i(s,bi); }
    applyFlip(s,bi);
    s->E += bd;
    { long stag = iter - lastImp; int extra = (int)(stag/3000); if(extra>40) extra=40;
      s->tabu[bi] = (int)(iter + tt_lo + rndint(s,tt_hi-tt_lo+1) + extra); }
    iter++;
    if(s->E < s->bestE){
      s->bestE=s->E; memcpy(s->best,p+N+1,sizeof(s->best)); lastImp=iter;
      saveGlobal(s);
    }
    if(iter - lastImp > maxNoImp){
      int mode = P_RESTARTMODE;
      if(mode==0) mode = 1 + (int)(rnd(s)%3);
      if(mode==1){
        for(int i=1;i<=N;i++) p[N+i]=(rnd(s)&1)?1:-1;
        fullRecompute(s);
      } else if(mode==2){
        for(int i=1;i<=N;i++) p[N+i]=s->best[i];
        int np = 2 + rndint(s,7);
        for(int z=0;z<np;z++) p[N+1+rndint(s,N)] *= -1;
        fullRecompute(s);
      } else {
        /* best 2-flip kick on current state */
        int bi2=-1,bj2=-1,bv=INT_MAX;
        int dl[N+2];
        for(int i=1;i<=N;i++) dl[i]=dE_i(s,i);
        for(int i=1;i<=N;i++){
          int ai=p[N+i];
          for(int j=i+1;j<=N;j++){
            int m=i-j; if(m<0) m=-m;
            int v = dl[i] + dl[j] + 8*ai*p[N+j]*(2*s->C[m]+s->R[i+j]
                    -2*ai*(p[N+i+m]+p[N+i-m]) -2*p[N+j]*(p[N+j+m]+p[N+j-m]));
            if(v<bv){ bv=v; bi2=i; bj2=j; }
          }
        }
        if(bi2>0){ applyFlip(s,bi2); applyFlip(s,bj2); s->E+=bv; }
      }
      for(int i=0;i<=N+1;i++) s->tabu[i]=0;
      lastImp=iter;
    }
  }
  s->iters=iter;
  return NULL;
}

int main(int argc,char**argv){
  if(argc>1 && strcmp(argv[1],"test")==0){
    /* verification of incremental updates */
    St* s=calloc(1,sizeof(St));
    s->rs=99991;
    for(int trial=0;trial<200;trial++){
      for(int i=0;i<PS;i++) s->p[i]=0;
      for(int i=1;i<=N;i++) s->p[N+i]=(rnd(s)&1)?1:-1;
      fullRecompute(s);
      for(int step=0;step<200;step++){
        int* p=s->p;
        long E0=s->E;
        /* check dE_i vs brute */
        for(int i=1;i<=N;i++){
          p[N+i]=-p[N+i];
          long E1=0;
          for(int k=1;k<N;k++){ int c=0; for(int q=1;q<=N-k;q++) c+=p[N+q]*p[N+q+k]; E1+=(long)c*c; }
          p[N+i]=-p[N+i];
          if(E1-E0 != dE_i(s,i)){
            printf("MISMATCH dE i=%d got %d want %ld\n", i, dE_i(s,i), E1-E0); return 1;
          }
        }
        int j=1+rndint(s,N);
        int d=dE_i(s,j);
        applyFlip(s,j);
        s->E+=d;
        /* recompute everything from scratch */
        long E1=0; int Cc[N+2];
        for(int k=1;k<N;k++){ int c=0; for(int q=1;q<=N-k;q++) c+=p[N+q]*p[N+q+k]; Cc[k]=c; E1+=(long)c*c; }
        if(E1!=s->E){ printf("E mismatch %ld vs %ld\n",E1,s->E); return 1; }
        for(int k=1;k<N;k++) if(Cc[k]!=s->C[k]){ printf("C mismatch k=%d\n",k); return 1; }
        for(int m=2;m<=2*N;m++){ int r=0; for(int i=1;i<=N;i++){ int t=m-i; if(t>=1&&t<=N) r+=p[N+i]*p[N+t]; } if(r!=s->R[m]){ printf("R mismatch m=%d %d vs %d\n",m,r,s->R[m]); return 1; } }
        for(int i=1;i<=N;i++){ int a=0; for(int t=1;t<=N;t++) if(t!=i){ int dd=t-i; if(dd<0)dd=-dd; a+=p[N+t]*s->C[dd]; } if(a!=s->A[i]){ printf("A mismatch i=%d %d vs %d\n",i,a,s->A[i]); return 1; } }
      }
    }
    printf("ALL OK\n");
    return 0;
  }
  double secs = argc>1? atof(argv[1]) : 10.0;
  int nthreads = 1;
  unsigned long long seed = argc>2? strtoull(argv[2],0,10) : 12345;
  if(argc>3) P_TTLO=atoi(argv[3]);
  if(argc>4) P_TTHI=atoi(argv[4]);
  if(argc>5) P_MAXNOIMP=atoi(argv[5]);
  if(argc>6) P_RESTARTMODE=atoi(argv[6]);
  St* st = calloc(nthreads, sizeof(St));
  pthread_t* th = malloc(sizeof(pthread_t)*nthreads);
  { FILE*f=fopen("/work/best.txt","r"); if(f){ char buf[4096]; if(fgets(buf,sizeof buf,f)){ int m=0; for(char*q=buf;*q&&m<N;q++){ if(*q=='+') g_best[++m]=1; else if(*q=='-') g_best[++m]=-1; } if(m==N){ long E=0; for(int k=1;k<N;k++){ int c=0; for(int i=1;i<=N-k;i++) c+=g_best[i]*g_best[i+k]; E+=(long)c*c; } g_bestE=E; fprintf(stderr,"loaded E=%ld\n",E);} } fclose(f);} }
  for(int t=0;t<nthreads;t++){ st[t].rs = seed*1000003ULL + 7919ULL*(t+1); st[t].id=t; }
  for(int t=0;t<nthreads;t++) pthread_create(&th[t],NULL,worker,&st[t]);
  struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
  double t0 = ts.tv_sec + ts.tv_nsec*1e-9;
  while(1){
    struct timespec t2; clock_gettime(CLOCK_MONOTONIC,&t2);
    double t = t2.tv_sec + t2.tv_nsec*1e-9;
    if(t-t0 >= secs) break;
    struct timespec sl = {0, 5000000}; nanosleep(&sl,NULL);
  }
  g_stop=1;
  for(int t=0;t<nthreads;t++) pthread_join(th[t],NULL);
  long tot=0; for(int t=0;t<nthreads;t++) tot+=st[t].iters;
  fprintf(stderr,"BEST E=%ld iters=%ld\n", g_bestE, tot);
  for(int i=1;i<=N;i++) putchar(g_best[i]>0?'+':'-');
  putchar('\n');
  return 0;
}
