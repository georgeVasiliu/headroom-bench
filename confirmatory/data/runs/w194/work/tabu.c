#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178

static int a[N];
static int C[N];
static int tabu[N];
static int besta[N];
static int curbest[N];
static int bestE;
static unsigned long long rngstate;

static inline unsigned int rnd(void){
  rngstate ^= rngstate << 13; rngstate ^= rngstate >> 7; rngstate ^= rngstate << 17;
  return (unsigned int)(rngstate >> 32);
}

static int computeE(void){
  int E=0;
  for(int k=1;k<N;k++){
    int c=0;
    for(int i=0;i+k<N;i++) c += a[i]*a[i+k];
    C[k]=c; E += c*c;
  }
  return E;
}

static void writebest(const char*path){
  char buf[N+2];
  for(int i=0;i<N;i++) buf[i] = a[i]>0?'+':'-';
  buf[N]='\n'; buf[N+1]=0;
  FILE*f=fopen(path,"w");
  if(f){ fputs(buf,f); fclose(f); }
}

int main(int argc,char**argv){
  unsigned long long seed = strtoull(argv[1],0,10);
  int tenure = atoi(argv[2]);
  long long staglim = atoll(argv[5]);
  double tlimit = atof(argv[3]);
  const char*path = argv[4];
  rngstate = seed*6364136223846793005ULL + 1442695040888963407ULL;
  if(!rngstate) rngstate=88172645463325252ULL;
  for(int i=0;i<10;i++) rnd();

  bestE = 1<<30;
  double t0 = (double)clock()/CLOCKS_PER_SEC;
  long long totalsteps=0;
  int runs=0;
  int delta[N];

  while(1){
    double el = (double)clock()/CLOCKS_PER_SEC - t0;
    if(el > tlimit) break;
    // random start
    for(int i=0;i<N;i++) a[i] = (rnd()&1)?1:-1;
    int E = computeE();
    for(int i=0;i<N;i++) tabu[i]=0;
    if(E<bestE){ bestE=E; memcpy(besta,a,sizeof(a)); writebest(path); }
    int lastImp=0;
    long long step=0;
    while(1){
      step++; totalsteps++;
      if((step & 255)==0){
        el = (double)clock()/CLOCKS_PER_SEC - t0;
        if(el > tlimit) break;
      }
      // evaluate all flips
      int bi=-1, bd=1<<30;
      for(int i=0;i<N;i++){
        int ai=a[i];
        int d=0;
        for(int k=1;k<N;k++){
          int t=0;
          if(i-k>=0) t += a[i-k];
          if(i+k<N) t += a[i+k];
          int dk = -2*ai*t;
          d += 2*C[k]*dk + dk*dk;
        }
        delta[i]=d;
        int isT = (tabu[i] > step);
        if(isT && !(E+d < bestE)) continue;
        if(d<bd){ bd=d; bi=i; }
      }
      if(bi<0){ // everything tabu: pick random
        bi = rnd()%N; bd = delta[bi];
      }
      int ai=a[bi];
      a[bi]=-ai;
      for(int k=1;k<N;k++){
        int t=0;
        if(bi-k>=0) t += a[bi-k];
        if(bi+k<N) t += a[bi+k];
        C[k] += -2*ai*t;
      }
      E += bd;
      tabu[bi] = step + tenure;
      if(E < bestE){
        bestE = E; memcpy(besta,a,sizeof(a)); writebest(path);
        lastImp = step;
      }
      if(step - lastImp > staglim) break;
    }
    runs++;
  }
  printf("best E=%d runs=%d steps=%lld\n", bestE, runs, totalsteps);
  return 0;
}
