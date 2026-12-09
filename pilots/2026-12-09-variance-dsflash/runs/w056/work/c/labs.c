#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>

#define N 178
static int a[N];
static int b[3*N];
static int C[N];
static long long E;
static int bestA[N];
static long long bestE = LLONG_MAX;

static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(){ return (double)(rnd()>>11)*(1.0/9007199254740992.0); }

static void computeAll(void){
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; }
  E=0; for(int k=1;k<N;k++) E += (long long)C[k]*C[k];
}
static inline long long deltaF(int i){
  int ai=a[i]; int *bb=b+N; long long d=0;
  for(int k=1;k<N;k++){ int dc = -2*ai*(bb[i-k]+bb[i+k]); d += 2LL*C[k]*dc + (long long)dc*dc; }
  return d;
}
static inline void applyFlip(int i, long long d){
  int ai=a[i]; int *bb=b+N;
  for(int k=1;k<N;k++){ int dc=-2*ai*(bb[i-k]+bb[i+k]); C[k]+=dc; }
  a[i]=-ai; b[N+i]=-ai; E+=d;
}
static void saveBest(void){
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  fprintf(stderr,"best E=%lld  merit=%.4f score=%lld\n", bestE, 178.0*178.0/(2.0*(double)bestE), 15842000000LL/bestE);
}
static void setSeq(const int*src){
  memcpy(a,src,sizeof(a));
  memset(b,0,sizeof(b));
  for(int i=0;i<N;i++) b[N+i]=a[i];
}
int main(int argc,char**argv){
  rs ^= (unsigned long long)atoi(argv[1]) * 0x9E3779B97F4A7C15ULL;
  for(int i=0;i<10;i++) rnd();
  int tenureBase = argc>2?atoi(argv[2]):14;
  int restarts = argc>3?atoi(argv[3]):0;
  // random start
  for(int i=0;i<N;i++) a[i] = (rnd()&1)?1:-1;
  a[0]=1;
  setSeq(a);
  computeAll();
  bestE=E; memcpy(bestA,a,sizeof(a));
  saveBest();
  int tabu[N]; for(int i=0;i<N;i++) tabu[i]=0;
  long long iter=0; long long sinceImp=0;
  long long bestRunE=E; long long iterLimit = 2000000LL;
  while(1){
    iter++;
    long long bd=LLONG_MAX; int bi=-1;
    for(int i=0;i<N;i++){
      long long d = deltaF(i);
      int isTabu = (tabu[i] > iter);
      if(isTabu && E+d >= bestRunE) continue;
      if(d < bd){ bd=d; bi=i; }
    }
    applyFlip(bi,bd);
    tabu[bi] = iter + tenureBase + (int)(rnd()%7);
    if(E < bestRunE){
      bestRunE=E; sinceImp=0;
      if(E<bestE){ bestE=E; memcpy(bestA,a,sizeof(a)); saveBest(); }
    } else sinceImp++;
    if(sinceImp > iterLimit){
      // restart from random
      for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1;
      a[0]=1;
      setSeq(a); computeAll();
      for(int i=0;i<N;i++) tabu[i]=0;
      bestRunE=E; sinceImp=0;
      restarts++;
    }
  }
  return 0;
}
