#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 650
static int W[N+1][N+1];
static int g_[N+1];
static signed char x[N+1];
static int L[N+1];

static unsigned long long rs;
static inline unsigned int rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned int)(rs>>33); }
static inline double rndd(){ return (rnd() & 0xFFFFFF) * (1.0/16777216.0); }

static long long compute_E(void){
  long long E=0;
  for(int d=1;d<=N;d++){ int t=0; for(int i=d;i<=N;i+=d){t+=x[i];E+=(long long)t*t;} }
  return E;
}
static void init_g(void){
  for(int p=1;p<=N;p++){ int s=0; for(int q=1;q<=N;q++) s+=x[q]*W[p][q]; g_[p]=s; }
}
static void buildW(void){
  for(int d=1;d<=N;d++){
    L[d]=N/d;
    for(int i=1;i<=L[d];i++) for(int j=1;j<=L[d];j++){
      int mx = i>j?i:j;
      W[i*d][j*d] += L[d]-mx+1;
    }
  }
}
/* acceptance table: probs[k] for delta = k*step, step to keep table small */
#define TAB 4096
static double probs[TAB];
static void rebuild_probs(double T){
  for(int k=0;k<TAB;k++) probs[k]=exp(-(double)k/T);
}
static inline int accept(int delta,double T){
  if(delta<=0) return 1;
  if(delta<TAB) return rndd()<probs[delta];
  return rndd()<exp(-(double)delta/T);
}

static long long curE;

static void flip(int p){
  int xp=x[p];
  int delta = -4*(xp*g_[p]-W[p][p]);
  x[p]=-xp;
  int d2=2*x[p];
  int *Wp=W[p];
  for(int q=1;q<=N;q++) g_[q]+=d2*Wp[q];
  curE+=delta;
}

static void descend(void){
  int improved=1;
  while(improved){
    improved=0;
    for(int p=1;p<=N;p++){
      int delta = -4*(x[p]*g_[p]-W[p][p]);
      if(delta<0){ flip(p); improved=1; }
    }
  }
}

/* two-flip descent */
static void descend2(void){
  int improved=1;
  while(improved){
    improved=0;
    for(int p=1;p<=N;p++){
      int xp=x[p]; int gp=g_[p];
      for(int q=p+1;q<=N;q++){
        int d = -4*(xp*gp - W[p][p] + x[q]*g_[q] - W[q][q]) + 8*xp*x[q]*W[p][q];
        if(d<0){ flip(p); flip(q); improved=1; goto next; }
      }
      next:;
    }
  }
}

static long long bestE; static signed char bestx[N+1];
static void savebest(void){
  FILE*f=fopen("best.txt","w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  fprintf(stderr,"best E=%lld score=%lld\n",bestE,1000000000LL/bestE);
}

static void random_init(void){
  for(int i=1;i<=N;i++) x[i] = (rnd()&1)?1:-1;
}

int main(int argc,char**argv){
  rs = argc>1? strtoull(argv[1],0,10) : 12345;
  if(rs==0) rs=88172645463325252ULL;
  long long budget_flips = argc>2? atoll(argv[2]) : 2000000;
  buildW();
  bestE = (long long)1e18;
  long long total=0;
  int restarts=0;
  while(total < budget_flips){
    random_init();
    init_g(); curE=compute_E();
    /* SA */
    long long fl = 200000;
    double T0 = 30.0, T1 = 0.15;
    double T=T0, cool=pow(T1/T0,1.0/fl);
    rebuild_probs(T);
    for(long long it=0; it<fl; it++){
      int p=1+rnd()%N;
      int xp=x[p];
      int delta = -4*(xp*g_[p]-W[p][p]);
      if(delta<=0 || (delta<TAB? rndd()<probs[delta] : rndd()<exp(-(double)delta/T))){
        x[p]=-xp; int d2=2*x[p]; int*Wp=W[p];
        for(int q=1;q<=N;q++) g_[q]+=d2*Wp[q];
        curE+=delta;
      }
      T*=cool;
      if((it&1023)==1023) rebuild_probs(T);
    }
    descend();
    if(curE<bestE){ bestE=curE; memcpy(bestx,x,N+1); savebest(); }
    total+=fl; restarts++;
    if((restarts%5)==0) fprintf(stderr,"restart %d total=%lld best=%lld\n",restarts,total,bestE);
  }
  printf("BEST %lld\n",bestE);
  FILE*f=fopen("best.txt","w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  return 0;
}
