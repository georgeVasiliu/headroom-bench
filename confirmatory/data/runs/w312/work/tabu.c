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
static const char* outf;
static void save(void){
  if(!outf) return;
  FILE*f=fopen(outf,"w"); for(int i=0;i<N;i++) fputc(bestA[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
static void load(const char*fn){
  FILE*f=fopen(fn,"r"); if(!f) return; int i=0,c; while((c=fgetc(f))!=EOF && i<N){ if(c=='+')a[i++]=1; else if(c=='-')a[i++]=-1;} fclose(f);
  while(i<N)a[i++]=1;
}
int main(int argc,char**argv){
  long iters = argc>1? atol(argv[1]) : 2000000;
  int seed = argc>2? atoi(argv[2]) : (int)time(NULL)^(int)getpid();
  int tmin = argc>3? atoi(argv[3]) : 6;
  int tmax = argc>4? atoi(argv[4]) : 18;
  const char* initf = argc>5? argv[5] : 0;
  outf = argc>6? argv[6] : 0;
  long stall = argc>7? atol(argv[7]) : 100000;
  rs = 88172645463325252ULL ^ (unsigned long long)(seed*2654435761u+1);
  for(int i=0;i<20;i++) rnd();
  bestE = 1<<30;
  if(initf){ load(initf); recompute(); if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));} }
  else { for(int i=0;i<N;i++) a[i]=(rnd()&1)?1:-1; recompute(); if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));} }
  save();
  int tabu[N]; for(int i=0;i<N;i++) tabu[i]=0;
  long lastimp=0;
  for(long t=1;t<=iters;t++){
    int bj=-1, bd=1<<30;
    for(int j=0;j<N;j++){
      int d=delta(j);
      if(tabu[j] > t && !(E+d < bestE)) continue;
      if(d<bd){bd=d;bj=j;}
    }
    if(bj<0){ bd=1<<30; for(int j=0;j<N;j++){int d=delta(j); if(d<bd){bd=d;bj=j;}} }
    flip(bj);
    tabu[bj] = t + tmin + (int)(rnd()% (unsigned)(tmax-tmin+1));
    if(E<bestE){bestE=E;memcpy(bestA,a,sizeof(a));lastimp=t;save();}
    if(t-lastimp>stall){
      memcpy(a,bestA,sizeof(a)); recompute();
      int m = 3 + (int)(rnd()%12);
      for(int q=0;q<m;q++) a[rnd()%N]*=-1;
      recompute(); lastimp=t; for(int i=0;i<N;i++) tabu[i]=0;
    }
  }
  fprintf(stderr,"best E=%d\n",bestE);
  return 0;
}
