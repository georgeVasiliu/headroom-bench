#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#define N 178
static int a[N], C[N];
static long long E;
static unsigned long long rs;
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndint(int m){ return (int)((rnd64()>>20)%(unsigned)m); }
static long long compute(void){ long long e=0; for(int k=1;k<N;k++){int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; e+=(long long)c*c;} return e; }
static inline long long de_flip(int i){
  int ai=a[i]; long long dE=0;
  for(int k=1;k<N;k++){
    int s=0; if(i+k<N) s+=a[i+k]; if(i-k>=0) s+=a[i-k];
    if(s) dE += -4LL*ai*C[k]*s/2 + 0; // placeholder
  }
  return dE;
}
static inline long long de2(int i){
  int ai=a[i]; long long dE=0;
  for(int k=1;k<N;k++){
    int s=0; if(i+k<N) s+=a[i+k]; if(i-k>=0) s+=a[i-k];
    int d=-2*ai*s;
    dE += 2LL*C[k]*d + (long long)d*d;
  }
  return dE;
}
static inline void do_flip(int i){
  int ai=a[i];
  for(int k=1;k<N;k++){
    int s=0; if(i+k<N) s+=a[i+k]; if(i-k>=0) s+=a[i-k];
    C[k]+= -2*ai*s;
  }
  a[i]=-ai;
}
static int best_a[N]; static long long bestE;
static void save(const char*p){ FILE*f=fopen(p,"w"); for(int i=0;i<N;i++) fputc(best_a[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
int main(int argc,char**argv){
  rs = argc>1?strtoull(argv[1],0,10):12345; if(!rs) rs=1;
  int L = argc>2?atoi(argv[2]):400000;
  int runs = argc>3?atoi(argv[3]):5;
  double T0 = argc>4?atof(argv[4]):40.0;
  bestE=1LL<<62;
  for(int r=0;r<runs;r++){
    for(int i=0;i<N;i++) a[i]=(rnd64()&1)?1:-1;
    E=compute();
    long long runbest=E;
    for(int t=0;t<L;t++){
      double thr = T0*(1.0-(double)t/(double)L);
      int i=rndint(N);
      long long d=de2(i);
      if(d<=thr){ do_flip(i); E+=d; if(E<bestE){bestE=E; memcpy(best_a,a,sizeof a);} if(E<runbest) runbest=E; }
    }
    fprintf(stderr,"run %d E=%lld runbest=%lld best=%lld F=%.3f\n",r,E,runbest,bestE,(double)N*N/(2.0*bestE));
  }
  save("/work/best.txt");
  printf("bestE=%lld F=%.4f\n",bestE,(double)N*N/(2.0*bestE));
  return 0;
}
