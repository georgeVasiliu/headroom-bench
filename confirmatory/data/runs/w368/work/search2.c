#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178
#define MSZ (3*N+8)
#define M (3*N)

static int pa[MSZ];
static int pr[4*N+8];
static int C[N];
static int a[N];
static long long E;
static long long delta[N];
static unsigned long long rs;

static inline unsigned int rnd(void){
  rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17;
  return (unsigned int)(rs >> 32);
}
static double now(void){
  struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t);
  return t.tv_sec + 1e-9*t.tv_nsec;
}
static void init_from(int *v){
  for(int i=0;i<MSZ;i++) pa[i]=0;
  for(int i=0;i<4*N+8;i++) pr[i]=0;
  for(int i=0;i<N;i++){ a[i]=v[i]; pa[N+i]=v[i]; pr[M-(N+i)]=v[i]; }
  for(int k=1;k<N;k++){
    int c=0; for(int i=0;i<N-k;i++) c += a[i]*a[i+k];
    C[k]=c;
  }
  E=0; for(int k=1;k<N;k++) E += (long long)C[k]*C[k];
}
static inline void compute_deltas(void){
  for(int j=0;j<N;j++){
    int c=N+j;
    const int *x = pr + (M-c+1);
    const int *y = pa + (c+1);
    const int *cc = C+1;
    int t=0;
    for(int k=0;k<N-1;k++) t += (x[k]+y[k])*cc[k];
    int m1 = (j < N-1-j) ? j : N-1-j;
    int one = 2*j-(N-1); if(one<0) one=-one;
    delta[j] = -4LL*pa[c]*t + 4*(4*m1+one);
  }
}
static inline void flip(int j){
  int c=N+j, aj=pa[c];
  for(int k=1;k<N;k++) C[k] -= 2*aj*(pa[c-k]+pa[c+k]);
  E += delta[j];
  pa[c]=-aj; pr[M-c]=-aj; a[j]=-aj;
}
static long long bestE;
static int besta[N];
int main(int argc,char**argv){
  double tlim = argc>1?atof(argv[1]):10;
  unsigned long long seed = argc>2?strtoull(argv[2],0,10):1;
  int tlo = argc>3?atoi(argv[3]):10;
  int thi = argc>4?atoi(argv[4]):20;
  int maxiter = argc>5?atoi(argv[5]):100000;
  rs = seed*6364136223846793005ULL+1442695040888963407ULL;
  for(int i=0;i<100;i++) rnd();
  bestE=1LL<<60;
  double t0=now(); long long tot=0; int restarts=0;
  int tabu[N]; int v[N];
  while(now()-t0<tlim){
    for(int i=0;i<N;i++) v[i]=(rnd()&1)?1:-1;
    init_from(v);
    for(int i=0;i<N;i++) tabu[i]=0;
    int iter=0;
    while(iter<maxiter && now()-t0<tlim){
      compute_deltas();
      int bj=-1; long long bd=1LL<<62;
      for(int j=0;j<N;j++){
        long long d=delta[j];
        if(tabu[j]>iter && E+d>=bestE) continue;
        if(d<bd){bd=d;bj=j;}
      }
      if(bj<0) for(int j=0;j<N;j++) if(delta[j]<bd){bd=delta[j];bj=j;}
      flip(bj);
      tabu[bj]=iter+tlo+(int)(rnd()%(unsigned)(thi-tlo+1));
      iter++;
      if(E<bestE){bestE=E; memcpy(besta,a,sizeof(a));}
    }
    tot+=iter; restarts++;
  }
  printf("tlo=%d thi=%d maxiter=%d BEST %lld restarts=%d iters=%lld time=%.2f\n",tlo,thi,maxiter,bestE,restarts,tot,now()-t0);
  return 0;
}
