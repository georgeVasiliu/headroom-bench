#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int x[N+1];
static int M[N+1];
static int off[N+1];
static int S[4400];
static int divs[N+1][40];
static int ndiv[N+1];
static long long Ecur;
static int bests[N+1];
static long long bestE;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndint(int n){return (int)(rnd64()%(unsigned long long)n);}
static inline double rnd01(){return (rnd64()>>11)*(1.0/9007199254740992.0);}

static void init_tables(){
  int tot=0;
  for(int d=1;d<=N;d++){M[d]=N/d;off[d]=tot;tot+=M[d];}
  for(int i=1;i<=N;i++)ndiv[i]=0;
  for(int d=1;d<=N;d++)for(int i=d;i<=N;i+=d)divs[i][ndiv[i]++]=d;
}
static void rebuild_S(){
  for(int d=1;d<=N;d++){int t=0;int*o=S+off[d];for(int m=1;m<=M[d];m++){t+=x[m*d];o[m-1]=t;}}
  Ecur=0;int tot=off[N]+M[N];
  for(int i=0;i<tot;i++)Ecur+=(long long)S[i]*S[i];
}
static inline long long delta(int i){
  int s=x[i];long long de=0;
  int k=ndiv[i];
  for(int j=0;j<k;j++){
    int d=divs[i][j];int m0=i/d;int Md=M[d];
    int*p=S+off[d]+m0-1;int cnt=Md-m0+1;
    for(int m=0;m<cnt;m++){de+=-4LL*s*p[m]+4;}
  }
  return de;
}
static inline void apply(int i,long long de){
  int s=x[i];x[i]=-s;
  int k=ndiv[i];
  for(int j=0;j<k;j++){
    int d=divs[i][j];int m0=i/d;int Md=M[d];
    int*p=S+off[d]+m0-1;int cnt=Md-m0+1;
    for(int m=0;m<cnt;m++)p[m]+=-2*s;
  }
  Ecur+=de;
}
static void savebest(){
  bestE=Ecur;for(int i=1;i<=N;i++)bests[i]=x[i];
}
static void loadbest(){
  for(int i=1;i<=N;i++)x[i]=bests[i];
  rebuild_S();
}
/* first-improvement steepest descent with random order */
static void descend(){
  int improved=1;
  while(improved){
    improved=0;
    /* random order */
    static int perm[N+1];
    for(int i=1;i<=N;i++)perm[i]=i;
    for(int i=N;i>1;i--){int j=1+rndint(i);int t=perm[i];perm[i]=perm[j];perm[j]=t;}
    for(int k=1;k<=N;k++){
      int i=perm[k];
      long long de=delta(i);
      if(de<0){apply(i,de);improved=1;}
    }
  }
}
static void printx(){
  for(int i=1;i<=N;i++)putchar(x[i]>0?'+':'-');
  putchar('\n');
}
static double now(){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}

int main(int argc,char**argv){
  /* usage: ls mode startfile outfile budget */
  const char*mode=argv[1];
  const char*sf=argv[2];
  const char*of=argv[3];
  double budget=atof(argv[4]);
  init_tables();
  FILE*f=fopen(sf,"r");
  int c,k=0;
  while((c=fgetc(f))!=EOF){if(c=='+'){x[++k]=1;}else if(c=='-'){x[++k]=-1;}}
  fclose(f);
  if(k!=N){printf("bad start %d\n",k);return 1;}
  rebuild_S();
  savebest();
  printf("start E=%lld\n",Ecur);
  descend(); if(Ecur<bestE)savebest();
  printf("after descent E=%lld\n",bestE);
  fflush(stdout);
  double t0=now();
  if(!strcmp(mode,"ils")){
    int kpert=4;
    while(now()-t0<budget){
      /* perturb from best */
      loadbest();
      int np=2+rndint(kpert);
      for(int j=0;j<np;j++){int i=1+rndint(N);apply(i,delta(i));}
      descend();
      if(Ecur<bestE){savebest();printf("t=%.1f E=%lld\n",now()-t0,bestE);fflush(stdout);}
    }
  } else if(!strcmp(mode,"sa")){
    /* simulated annealing with restarts */
    double T=60.0;
    int steps=0;
    while(now()-t0<budget){
      int i=1+rndint(N);
      long long de=delta(i);
      if(de<=0||rnd01()<exp(-(double)de/T)){apply(i,de);if(Ecur<bestE){savebest();printf("t=%.1f E=%lld\n",now()-t0,bestE);fflush(stdout);}}
      steps++;
      T*=0.9999995;
      if(T<0.4){loadbest();T=8.0;}
    }
    printf("steps %d\n",steps);
  }
  FILE*g=fopen(of,"w");
  for(int i=1;i<=N;i++)fputc(bests[i]>0?'+':'-',g);
  fputc('\n',g);fclose(g);
  printf("BEST %lld\n",bestE);
  return 0;
}
