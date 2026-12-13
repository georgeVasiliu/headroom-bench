#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <pthread.h>
#include <time.h>
#include <limits.h>

#define N 178

static pthread_mutex_t mtx = PTHREAD_MUTEX_INITIALIZER;
static int g_best[N+2];
static long g_bestE = LONG_MAX;
static volatile int g_stop = 0;

typedef struct {
  int a[N+2];
  int C[N+1];
  long E;
  int best[N+2];
  long bestE;
  unsigned long long rs;
  int id;
  int tabu[N+2];
} St;

static inline unsigned long long rnd(St*s){
  unsigned long long x=s->rs; x^=x<<13; x^=x>>7; x^=x<<17; s->rs=x; return x;
}
static inline int rndint(St*s,int m){ return (int)(rnd(s)%(unsigned long long)m); }

static void compute(St*s){
  long E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=1;i<=N-k;i++) c+=s->a[i]*s->a[i+k]; s->C[k]=c; E+=(long)c*c; }
  s->E=E;
}

static inline long deltaE(St*s,int i){
  const int*a=s->a; const int*C=s->C; int ai=a[i]; long d=0;
  for(int k=1;k<N;k++){
    int t=0;
    if(i+k<=N) t+=a[i+k];
    if(i-k>=1) t+=a[i-k];
    int dC=-2*ai*t;
    d += 2L*C[k]*dC + (long)dC*dC;
  }
  return d;
}

static void saveGlobal(St*s){
  pthread_mutex_lock(&mtx);
  if(s->bestE < g_bestE){
    g_bestE = s->bestE;
    memcpy(g_best, s->best, sizeof(g_best));
    FILE*f=fopen("/work/best.txt","w");
    for(int i=1;i<=N;i++) fputc(g_best[i]>0?'+':'-', f);
    fputc('\n',f); fclose(f);
    fprintf(stderr,"E=%ld\n", g_bestE);
  }
  pthread_mutex_unlock(&mtx);
}



static void* worker(void*arg){
  St* s = (St*)arg;
  long tenureBase = 12;
  int maxNoImp = 30000;
  long iter=0;
  // init
  for(int i=1;i<=N;i++) s->a[i] = (rnd(s)&1)?1:-1;
  compute(s);
  memcpy(s->best,s->a,sizeof(s->a)); s->bestE=s->E;
  for(int i=0;i<=N+1;i++) s->tabu[i]=0;
  long lastImp=0;
  while(!g_stop){
    int bi=-1; long bd=LONG_MAX;
    for(int i=1;i<=N;i++){
      long d=deltaE(s,i);
      int isTabu = (s->tabu[i] > iter);
      if(isTabu && !(s->E+d < s->bestE)) continue;
      if(d<bd){ bd=d; bi=i; }
      else if(d==bd && bi>=0 && (rnd(s)&1)){ bi=i; }
    }
    if(bi<0){
      // all tabu: pick random
      bi = 1+rndint(s,N);
      bd = deltaE(s,bi);
    }
    // apply
    int ai=s->a[bi];
    for(int k=1;k<N;k++){
      int t=0;
      if(bi+k<=N) t+=s->a[bi+k];
      if(bi-k>=1) t+=s->a[bi-k];
      s->C[k] += -2*ai*t;
    }
    s->a[bi]=-ai;
    s->E += bd;
    s->tabu[bi] = (int)(iter + tenureBase + rndint(s,10));
    iter++;
    if(s->E < s->bestE){
      s->bestE=s->E; memcpy(s->best,s->a,sizeof(s->a)); lastImp=iter;
      saveGlobal(s);
    }
    if(iter - lastImp > maxNoImp){
      // restart: random, but keep best with small perturbation sometimes
      if(rnd(s)&1){
        for(int i=1;i<=N;i++) s->a[i]=(rnd(s)&1)?1:-1;
      } else {
        memcpy(s->a,s->best,sizeof(s->a));
        int p = 4 + rndint(s,10);
        for(int q=0;q<p;q++) s->a[1+rndint(s,N)] *= -1;
      }
      compute(s);
      for(int i=0;i<=N+1;i++) s->tabu[i]=0;
      lastImp=iter;
    }
  }
  return NULL;
}

int main(int argc,char**argv){
  double secs = argc>1? atof(argv[1]) : 10.0;
  int nthreads = argc>2? atoi(argv[2]) : 1;
  unsigned long long seed = argc>3? strtoull(argv[3],0,10) : 12345;
  St* st = calloc(nthreads, sizeof(St));
  pthread_t* th = malloc(sizeof(pthread_t)*nthreads);
  for(int t=0;t<nthreads;t++){ st[t].rs = seed + 1000003ULL*(t+1); st[t].id=t; }
  for(int t=0;t<nthreads;t++) pthread_create(&th[t],NULL,worker,&st[t]);
  struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts);
  double t0 = ts.tv_sec + ts.tv_nsec*1e-9;
  while(1){
    struct timespec t2; clock_gettime(CLOCK_MONOTONIC,&t2);
    double t = t2.tv_sec + t2.tv_nsec*1e-9;
    if(t-t0 >= secs) break;
    struct timespec sl = {0, 10000000}; nanosleep(&sl,NULL);
  }
  g_stop=1;
  for(int t=0;t<nthreads;t++) pthread_join(th[t],NULL);
  fprintf(stderr,"BEST E=%ld\n", g_bestE);
  for(int i=1;i<=N;i++) putchar(g_best[i]>0?'+':'-');
  putchar('\n');
  return 0;
}
