#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int Kd[N+1], off[N+1];
static int P[6000];
static int x[N+1], bestx[N+1], curx[N+1];
static long long E, bestE, curE;
static int divs[N+1][40], ndiv[N+1];
static int A[N+1][N+1];
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd()%(unsigned long long)n); }
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

static void setup(void){
  for(int d=1; d<=N; d++) Kd[d]=N/d;
  int o=0;
  for(int d=1; d<=N; d++){ off[d]=o; o+=Kd[d]+1; }
  for(int p=1; p<=N; p++){ ndiv[p]=0; for(int d=1; d<=p; d++) if(p%d==0) divs[p][ndiv[p]++]=d; }
  for(int p=1;p<=N;p++) for(int q=1;q<=N;q++) A[p][q]=0;
  for(int d=1; d<=N; d++){ int K=Kd[d];
    for(int a=1;a<=K;a++) for(int b=1;b<=K;b++) A[a*d][b*d] += K-(a>b?a:b); }
}
static void recompute(void){
  E=0;
  for(int d=1; d<=N; d++){ int b=off[d], t=0; P[b]=0;
    for(int m=1; m<=Kd[d]; m++){ t+=x[m*d]; P[b+m]=P[b+m-1]+t; E+=(long long)t*t; } }
}
static inline long long delta_flip(int p){
  int dl=-2*x[p]; long long s=0;
  for(int i=0;i<ndiv[p];i++){
    int d=divs[p][i]; int t=p/d; int b=off[d];
    long long Q=(long long)P[b+Kd[d]]-P[b+t-1];
    int cnt=Kd[d]-t+1;
    s += 2LL*dl*Q + 4LL*cnt;
  }
  return s;
}
static inline void do_flip(int p){
  int dl=-2*x[p];
  for(int i=0;i<ndiv[p];i++){
    int d=divs[p][i]; int t=p/d; int b=off[d];
    long long Q=(long long)P[b+Kd[d]]-P[b+t-1];
    int cnt=Kd[d]-t+1;
    E += 2LL*dl*Q + 4LL*cnt;
    for(int m=t;m<=Kd[d];m++) P[b+m] += dl*(m-t+1);
  }
  x[p]=-x[p];
}
static int perm[N+1], perm2[N+1];
static void shuffle(int *a,int n){ for(int i=n;i>1;i--){ int j=rndn(i); int t=a[i]; a[i]=a[j]; a[j]=t; } }
static void descent1(void){
  for(int i=1;i<=N;i++) perm[i]=i;
  int improved=1;
  while(improved){
    improved=0; shuffle(perm,N);
    for(int i=1;i<=N;i++){ int p=perm[i];
      if(delta_flip(p)<0){ do_flip(p); improved=1; } }
  }
}
static void descent2(double tstop){
  double st=now();
  for(int i=1;i<=N;i++) perm2[i]=i;
  int improved=1;
  while(improved){
    improved=0; shuffle(perm2,N);
    for(int ip=1; ip<=N; ip++){
      int p=perm2[ip];
      long long dp=delta_flip(p);
      int dlp=-2*x[p];
      for(int iq=1; iq<=N; iq++){
        int q=perm2[iq]; if(q==p) continue;
        long long d2 = dp + delta_flip(q) + 2LL*dlp*(-2*x[q])*A[p][q];
        if(d2<0){ do_flip(p); do_flip(q); improved=1; break; }
      }
      if(now()-st>tstop) return;
    }
  }
}
static void save_best(void){
  if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x));
    FILE*f=fopen("/work/best.txt","w");
    for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
  }
}
static void load_incumbent(const char*path){
  FILE*f=fopen(path,"r"); if(!f) return;
  int c,i=0; while((c=fgetc(f))!=EOF && i<N){ if(c=='+'){x[++i]=1;} else if(c=='-'){x[++i]=-1;} }
  fclose(f);
  if(i!=N){ for(int j=1;j<=N;j++) x[j]=1; }
  recompute();
}
int main(int argc,char**argv){
  double timelimit = argc>1? atof(argv[1]) : 20.0;
  if(argc>2) rs = strtoull(argv[2],0,10)*2654435761ULL+12345;
  double T0 = argc>3? atof(argv[3]) : 3.0;
  setup();
  double st=now();
  load_incumbent("/work/best.txt");
  bestE=E; memcpy(bestx,x,sizeof(x));
  fprintf(stderr,"incumbent E=%lld\n",E);
  descent1(); save_best();
  descent2(timelimit*0.2); descent1(); save_best();
  memcpy(curx,bestx,sizeof(x)); curE=bestE;
  fprintf(stderr,"after d1d2 E=%lld t=%.2f\n",bestE,now()-st);
  long long it=0, fails=0;
  while(now()-st < timelimit){
    memcpy(x,curx,sizeof(x)); recompute();
    int k;
    unsigned long long r=rnd()%16;
    if(r==0) k = 25 + rndn(60); else k = 2 + rndn(20);
    for(int j=0;j<k;j++) do_flip(1+rndn(N));
    descent1();
    descent2(0.5); descent1();
    it++;
    save_best();
    if(E<=curE){ memcpy(curx,x,sizeof(x)); curE=E; fails=0; }
    else if(E<=curE+60 && (rnd()%3)){ memcpy(curx,x,sizeof(x)); curE=E; fails++; }
    else fails++;
    if(fails>25){ memcpy(curx,bestx,sizeof(x)); curE=bestE; fails=0; }
    if((it%40)==0){
      memcpy(x,bestx,sizeof(x)); recompute();
      double T=T0; int steps = 400000+rndn(400000);
      for(int step=0;step<steps;step++){
        int p=1+rndn(N);
        long long d=delta_flip(p);
        if(d<=0 || (double)rnd()/18446744073709551616.0 < exp(-(double)d/T)) do_flip(p);
        T*=0.999985; if(T<0.05) T=0.05;
      }
      descent1(); save_best();
      descent2(0.5); descent1(); save_best();
      memcpy(curx,bestx,sizeof(x)); curE=bestE; fails=0;
    }
  }
  fprintf(stderr,"bestE=%lld iters=%lld\n",bestE,it);
  return 0;
}
