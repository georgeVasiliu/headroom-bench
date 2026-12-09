#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 178
static int a[N], bestA[N];
static int C[N];
static long bestE;
static unsigned long long rs = 0x243F6A8885A308D3ULL;

static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(xr()%(unsigned long long)n); }
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+1e-9*t.tv_nsec; }

static long initE(void){
  long e=0;
  for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;e+=(long)c*c;}
  return e;
}
static inline int deltaFlip(int j){
  const int aj=a[j];
  const int lim = j<N-1-j?j:N-1-j;
  int A=0,B=0;
  for(int k=1;k<=lim;k++){ A += C[k]*(a[j+k]+a[j-k]); B += a[j-k]*a[j+k]; }
  int res = -4*aj*A + 8*(lim+B);
  if(j<N-1-j){ const int hi=N-1-j; for(int k=j+1;k<=hi;k++) res += 4 - 4*aj*C[k]*a[j+k]; }
  else { for(int k=N-j;k<=j;k++) res += 4 - 4*aj*C[k]*a[j-k]; }
  return res;
}
static inline void doflip(int j){
  const int aj=a[j];
  for(int k=1;k<N;k++){
    int lo = (j-k>=0)? a[j-k]:0;
    int hi = (j+k<N)? a[j+k]:0;
    C[k] -= 2*aj*(lo+hi);
  }
  a[j] = -aj;
}
static void saveBest(void){
  FILE *f=fopen("best.txt","w");
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
static int loadSeq(const char*name,int*out){
  FILE*f=fopen(name,"r"); if(!f) return 0;
  int c,i=0; while((c=fgetc(f))!=EOF && i<N){ if(c=='+') out[i++]=1; else if(c=='-') out[i++]=-1; }
  fclose(f); return i==N;
}

/* best improving pair move: returns 1 if found (bi,bj,bd) */
static int bestPair(int *pi,int *pj,int *pd){
  int bd=0, bi=-1, bj=-1;
  for(int i=0;i<N;i++){
    int di=deltaFlip(i);
    doflip(i);
    for(int j=i+1;j<N;j++){
      int d=di+deltaFlip(j);
      if(d<bd){ bd=d; bi=i; bj=j; }
    }
    doflip(i);
  }
  *pi=bi; *pj=bj; *pd=bd;
  return bi>=0;
}

int main(int argc,char**argv){
  double tlimit = argc>1?atof(argv[1]):10.0;
  double kickfrac = argc>2?atof(argv[2]):0.5;
  rs ^= (unsigned long long)time(NULL)*1000003ULL ^ ((unsigned long long)(now()*1e6)*2654435761ULL);
  for(int i=0;i<20;i++) xr();
  int seed[N];
  if(!loadSeq("best.txt",seed)){ printf("no seed\n"); return 1; }
  memcpy(a,seed,sizeof(a)); bestE=initE(); memcpy(bestA,a,sizeof(a));
  printf("start E=%ld\n",bestE);
  double t0=now();
  long iters=0;
  int cur[N];
  while(now()-t0<tlimit){
    /* perturb from best */
    memcpy(a,bestA,sizeof(a)); long E=initE();
    if(kickfrac>0){
      int k=2+rndn(6);
      for(int t=0;t<k;t++){ int p=rndn(N); a[p]=-a[p]; }
      E=initE();
    }
    int steps=0;
    while(steps<400){
      int bi,bj,bd;
      if(!bestPair(&bi,&bj,&bd)) break;
      int di=deltaFlip(bi); doflip(bi); int dj=deltaFlip(bj); doflip(bj);
      E += di+dj; steps++; iters++;
      if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(a)); saveBest(); printf("E=%ld F=%.4f\n",bestE,(double)N*N/(2.0*bestE)); fflush(stdout); }
      if(now()-t0>tlimit) break;
    }
  }
  printf("final bestE=%ld F=%.4f pairscans=%ld\n",bestE,(double)N*N/(2.0*bestE),iters);
  saveBest();
  (void)cur;
  return 0;
}
