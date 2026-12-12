#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define N 178

static int a[N];
static int C[N];
static long long E;
static int tabu[N];
static uint64_t rs = 88172645463325252ULL;

static inline uint64_t xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }

static void computeC(void){
  for(int k=1;k<N;k++){int c=0;for(int i=0;i<N-k;i++)c+=a[i]*a[i+k];C[k]=c;}
  long long e=0;for(int k=1;k<N;k++)e+=(long long)C[k]*C[k];E=e;
}

static void savebest(const char*path,int*b){
  FILE*f=fopen(path,"w"); if(!f)return;
  for(int i=0;i<N;i++) fputc(b[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}

static inline long long delta(int j){
  int aj=a[j];
  long long d=0;
  int m = j<N-1-j?j:N-1-j;
  for(int k=1;k<=m;k++){
    int sk=a[j-k]+a[j+k];
    d += -4LL*C[k]*aj*sk + 4LL*sk*sk;
  }
  int mx = j>N-1-j?j:N-1-j;
  for(int k=m+1;k<=mx;k++){
    int sk = (j-k>=0)?a[j-k]:a[j+k];
    d += -4LL*C[k]*aj*sk + 4;
  }
  return d;
}

int main(int argc,char**argv){
  double tlim = argc>1?atof(argv[1]):10.0;
  unsigned seed = argc>2?(unsigned)strtoul(argv[2],0,10):12345;
  const char*outpath = argc>3?argv[3]:"best.txt";
  int tenure = argc>4?atoi(argv[4]):10;
  rs ^= (uint64_t)seed*2654435761u+1;
  for(int i=0;i<10;i++) xr();
  clock_t t0=clock();
  long long bestE = 1LL<<60; int besta[N];
  long long iters=0;
  for(int i=0;i<N;i++)a[i]=(xr()&1)?1:-1;
  computeC();
  long long lastimp=0;
  long long stall = 100000;
  while(1){
    if((iters&255)==0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlim) break;
    int bj=-1, btj=-1; long long bd=1LL<<60, btd=1LL<<60;
    for(int j=0;j<N;j++){
      long long d=delta(j);
      if(tabu[j]>iters){
        if(d<btd){btd=d;btj=j;}
        if(!(E+d<bestE)) continue;
      }
      if(d<bd){bd=d;bj=j;}
    }
    int j; if(bj<0){ j=btj; bd=btd; } else j=bj;
    int aj=a[j];
    for(int k=1;k<N;k++){
      int sk=0;
      if(j-k>=0)sk+=a[j-k];
      if(j+k<N)sk+=a[j+k];
      C[k] -= 2*aj*sk;
    }
    a[j]=-aj;
    E += bd;
    tabu[j] = (int)(iters + tenure + (xr()%5));
    iters++;
    if(E<bestE){
      bestE=E; memcpy(besta,a,sizeof(a)); savebest(outpath,besta);
      lastimp=iters;
      fprintf(stderr,"it %lld E %lld\n",iters,bestE);
    }
    if(iters-lastimp > stall){
      for(int i=0;i<N;i++)a[i]=(xr()&1)?1:-1;
      computeC();
      memset(tabu,0,sizeof(tabu));
      lastimp=iters;
    }
  }
  fprintf(stderr,"done iters %lld bestE %lld\n",iters,bestE);
  savebest(outpath,besta);
  return 0;
}
