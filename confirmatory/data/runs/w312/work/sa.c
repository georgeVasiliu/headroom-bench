#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#include <unistd.h>
#define N 178
static int a[N], C[N], E;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rndd(){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static void recompute(void){ E=0; for(int k=1;k<N;k++){int c=0;for(int i=0;i+k<N;i++)c+=a[i]*a[i+k];C[k]=c;E+=c*c;} }
static inline int delta(int j){
  int aj=a[j], d=0;
  for(int k=1;k<N;k++){
    int s=0; if(j+k<N) s+=a[j+k]; if(j-k>=0) s+=a[j-k];
    int dc=-2*aj*s;
    d += 2*C[k]*dc + dc*dc;
  }
  return d;
}
static inline void flip(int j){
  int aj=a[j];
  for(int k=1;k<N;k++){
    int s=0; if(j+k<N) s+=a[j+k]; if(j-k>=0) s+=a[j-k];
    int dc=-2*aj*s;
    E += 2*C[k]*dc + dc*dc; C[k]+=dc;
  }
  a[j]=-aj;
}
static int bestA[N], bestE;
int main(int argc,char**argv){
  long iters = argc>1? atol(argv[1]) : 2000000;
  double T0 = argc>2? atof(argv[2]) : 6.0;
  double T1 = argc>3? atof(argv[3]) : 0.30;
  int seed = argc>4? atoi(argv[4]) : (int)time(NULL)^(int)getpid();
  rs = 88172645463325252ULL ^ (unsigned long long)(seed*2654435761u+1);
  for(int i=0;i<20;i++) rnd();
  bestE = 1<<30;
  // initial: random
  for(int i=0;i<N;i++) a[i] = (rnd()&1)?1:-1;
  recompute();
  double T=T0, cool = pow(T1/T0, 1.0/(double)(iters/8>1?iters/8:1));
  for(long t=0;t<iters;t++){
    int j = (int)(rnd()%(unsigned)N);
    int d = delta(j);
    if(d<=0 || rndd() < exp(-(double)d/T)) { flip(j); if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));} }
    T*=cool; if(T<T1)T=T1;
  }
  // greedy descent to local min
  int improved=1;
  while(improved){ improved=0;
    for(int j=0;j<N;j++){ if(delta(j)<0){flip(j); improved=1;} }
  }
  if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));}
  fprintf(stderr,"best E=%d\n",bestE);
  for(int i=0;i<N;i++) putchar(bestA[i]>0?'+':'-');
  putchar('\n');
  return 0;
}
