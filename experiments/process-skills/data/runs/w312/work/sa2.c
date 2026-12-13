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
static void quench(void){ int imp=1; while(imp){imp=0; for(int j=0;j<N;j++){ if(delta(j)<0){flip(j);imp=1;} }} }
int main(int argc,char**argv){
  long total = argc>1? atol(argv[1]) : 100000000;
  double T0 = argc>2? atof(argv[2]) : 10.0;
  double Tend = argc>3? atof(argv[3]) : 0.05;
  int seed = argc>4? atoi(argv[4]) : (int)time(NULL)^(int)getpid();
  int cyc = argc>5? atoi(argv[5]) : 8;
  rs = 88172645463325252ULL ^ (unsigned long long)(seed*2654435761u+1);
  for(int i=0;i<20;i++) rnd();
  bestE = 1<<30;
  long per = total/cyc;
  for(int c=0;c<cyc;c++){
    if(c==0 || rndd()<0.35){ for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1; }
    else { memcpy(a,bestA,sizeof(a)); int m=2+(int)(rnd()%6); for(int t=0;t<m;t++) a[rnd()%N]*=-1; }
    recompute();
    double cool = pow(Tend/T0, 1.0/(double)per);
    double T=T0;
    for(long t=0;t<per;t++){
      int j=(int)(rnd()%(unsigned)N);
      int d=delta(j);
      if(d<=0 || rndd()<exp(-(double)d/T)) flip(j);
      T*=cool; if(T<Tend) T=Tend;
    }
    quench();
    if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));}
  }
  fprintf(stderr,"best E=%d\n",bestE);
  for(int i=0;i<N;i++) putchar(bestA[i]>0?'+':'-');
  putchar('\n');
  return 0;
}
