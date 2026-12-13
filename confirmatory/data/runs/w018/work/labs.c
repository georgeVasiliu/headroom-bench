#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#define N 178
#define PAD 256
static int bp_arr[2*PAD+N+8];
static int *bp = bp_arr+PAD;
static int a[N+2];
static int C[N];
static int bestA[N+2];
static long long E, bestE;
static unsigned long long rs;

static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)((rnd()>>11)%(unsigned)m); }

static long long fullE(void){
  long long e=0;
  for(int k=1;k<N;k++){ int s=0; for(int i=1;i+k<=N;i++) s+=a[i]*a[i+k]; C[k]=s; e+=(long long)s*s; }
  return e;
}

static inline int deltaOf(int i){
  int ai=bp[i]; int d=0;
  for(int k=1;k<N;k++){ int t=ai*(bp[i-k]+bp[i+k]); d += t*(t-C[k]); }
  return 4*d;
}

static inline void applyFlip(int i,int d){
  int ai=bp[i];
  for(int k=1;k<N;k++){ C[k] += -2*ai*(bp[i-k]+bp[i+k]); }
  bp[i]=-ai; a[i]=-ai; E += d;
}

static void saveBest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static void loadA(void){
  memset(bp_arr,0,sizeof bp_arr);
  for(int i=1;i<=N;i++) bp[i]=a[i];
  E=fullE();
}

int main(int argc,char**argv){
  rs = 88172645463325252ull ^ (strtoull(argv[1],0,10)*0x9E3779B97F4A7C15ull);
  if(!rs) rs=12345;
  double tlim = atof(argv[2]);
  int tbase=atoi(argv[3]), trange=atoi(argv[4]);
  int stall=atoi(argv[5]);
  const char* out = argv[6];
  clock_t t0=clock();
  bestE = LLONG_MAX;
  int tabu[N+2];
  for(int i=0;i<=N+1;i++) tabu[i]=0;
  long long step=0, total=0;
  int noimp=0;
  int restarts=0;
  /* random init */
  for(int i=1;i<=N;i++) a[i] = (rnd()&1)?1:-1;
  loadA();
  if(E<bestE){bestE=E;memcpy(bestA,a,sizeof a);saveBest(out);}
  while(1){
    total++;
    if(((++step)&63)==0 && (double)(clock()-t0) > tlim*CLOCKS_PER_SEC) break;
    int bi=-1,bd=INT_MAX;
    for(int i=1;i<=N;i++){
      int d=deltaOf(i);
      if(tabu[i]>step && E+d>=bestE) continue;
      if(d<bd){bd=d;bi=i;}
      else if(d==bd && (rnd()&1)) bi=i;
    }
    applyFlip(bi,bd);
    tabu[bi]=step+tbase+rndint(trange);
    if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof a); saveBest(out); noimp=0; }
    else noimp++;
    if(noimp>stall){
      /* restart: perturb best (or fresh random occasionally) */
      restarts++;
      if((restarts&3)==3){
        for(int i=1;i<=N;i++) a[i]=(rnd()&1)?1:-1;
      } else {
        memcpy(a,bestA,sizeof a);
        int p=4+rndint(12);
        for(int j=0;j<p;j++){ int i=1+rndint(N); a[i]=-a[i]; }
      }
      loadA();
      noimp=0;
      step=0;
      for(int i=0;i<=N+1;i++) tabu[i]=0;
    }
  }
  fprintf(stderr,"bestE=%lld restarts=%d steps=%lld\n",bestE,restarts,total);
  saveBest(out);
  printf("%lld\n",bestE);
  return 0;
}
