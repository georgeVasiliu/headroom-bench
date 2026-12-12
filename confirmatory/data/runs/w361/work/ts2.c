#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>
#include <time.h>
#include <limits.h>

#define N 178
#define PS (3*N+8)

static pthread_mutex_t mtx = PTHREAD_MUTEX_INITIALIZER;
static int g_best[N+2];
static long g_bestE = LONG_MAX;
static volatile int g_stop = 0;

typedef struct {
  int p[PS];        /* offset-N array, p[N+t]=a_t */
  int C[N+2];
  long E;
  int best[N+2];
  long bestE;
  unsigned long long rs;
  int id;
  int tabu[N+2];
  long iters;
} St;

static inline unsigned long long rnd(St*s){
  unsigned long long x=s->rs; x^=x<<13; x^=x>>7; x^=x<<17; s->rs=x; return x;
}
static inline int rndint(St*s,int m){ return (int)(rnd(s)%(unsigned long long)m); }

static void compute(St*s){
  long E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=1;i<=N-k;i++) c+=s->p[N+i]*s->p[N+i+k]; s->C[k]=c; E+=(long)c*c; }
  s->E=E;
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

static void* worker(void*arg){
  St* s = (St*)arg;
  int tt_lo = 8 + (s->id%4)*4;
  int tt_hi = tt_lo + 8;
  int maxNoImp = 20000 + (s->id%3)*20000;
  long iter=0, lastImp=0;
  int* p = s->p;
  for(int i=0;i<PS;i++) s->p[i]=0;
  for(int i=1;i<=N;i++) s->p[N+i] = (rnd(s)&1)?1:-1;
  compute(s);
  memcpy(s->best,s->p+N+1,sizeof(s->best)); s->bestE=s->E;
  saveGlobal(s);
  for(int i=0;i<=N+1;i++) s->tabu[i]=0;
  while(!g_stop){
    int bi=-1, bd=INT_MAX;
    for(int i=1;i<=N;i++){
      int A=0,B=0;
      const int* q=p+N+i;
      for(int k=1;k<N;k++){ int u=q[k]+q[-k]; A+=s->C[k]*u; B+=u*u; }
      int d = 4*(B - p[N+i]*A);
      if(s->tabu[i] > iter && !(s->E+d < s->bestE)) continue;
      if(d<bd){ bd=d; bi=i; }
    }
    if(bi<0){ bi=1+rndint(s,N); 
      int A=0,B=0; const int* q=p+N+bi;
      for(int k=1;k<N;k++){ int u=q[k]+q[-k]; A+=s->C[k]*u; B+=u*u; }
      bd = 4*(B - p[N+bi]*A);
    }
    int aj = p[N+bi];
    /* update C */
    const int* q=p+N+bi;
    for(int k=1;k<N;k++){ int v=q[k]+q[-k]; s->C[k] += -2*aj*v; }
    p[N+bi] = -aj;
    s->E += bd;
    s->tabu[bi] = (int)(iter + tt_lo + rndint(s,tt_hi-tt_lo+1));
    iter++;
    if(s->E < s->bestE){
      s->bestE=s->E; memcpy(s->best,s->p+N+1,sizeof(s->best)); lastImp=iter;
      saveGlobal(s);
    }
    if(iter - lastImp > maxNoImp){
      if(rnd(s)&1){
        for(int i=1;i<=N;i++) p[N+i]=(rnd(s)&1)?1:-1;
      } else {
        for(int i=1;i<=N;i++) p[N+i]=s->best[i];
        int np = 3 + rndint(s,8);
        for(int z=0;z<np;z++) p[N+1+rndint(s,N)] *= -1;
      }
      compute(s);
      for(int i=0;i<=N+1;i++) s->tabu[i]=0;
      lastImp=iter;
    }
  }
  s->iters=iter;
  return NULL;
}

int main(int argc,char**argv){
  double secs = argc>1? atof(argv[1]) : 10.0;
  int nthreads = argc>2? atoi(argv[2]) : 1;
  unsigned long long seed = argc>3? strtoull(argv[3],0,10) : 12345;
  St* st = calloc(nthreads, sizeof(St));
  pthread_t* th = malloc(sizeof(pthread_t)*nthreads);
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
