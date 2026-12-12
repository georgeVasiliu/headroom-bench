#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int Kd[N+1], off[N+1];
static int P[6000];
static int x[N+1], bestx[N+1];
static long long E, bestE;
static int divs[N+1][40], ndiv[N+1];
static unsigned long long rs = 88172645463325252ULL;
static double T0;
static inline unsigned long long rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndn(int n){ return (int)(rnd()%(unsigned long long)n); }

static void setup(void){
  for(int d=1; d<=N; d++) Kd[d]=N/d;
  int o=0;
  for(int d=1; d<=N; d++){ off[d]=o; o+=Kd[d]+1; }
  for(int p=1; p<=N; p++){ ndiv[p]=0; for(int d=1; d<=p; d++) if(p%d==0) divs[p][ndiv[p]++]=d; }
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
static int perm[N+1];
static void descent(void){
  for(int i=1;i<=N;i++) perm[i]=i;
  int improved=1;
  while(improved){
    improved=0;
    for(int i=N;i>1;i--){ int j=1+rndn(i); int t=perm[i]; perm[i]=perm[j]; perm[j]=t; }
    for(int i=1;i<=N;i++){ int p=perm[i];
      if(delta_flip(p)<0){ do_flip(p); improved=1; } }
  }
}
static void save_best(void){
  if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x));
    FILE*f=fopen("/work/best.txt","w");
    for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
    fputc('\n',f); fclose(f);
  }
}
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+1e-9*ts.tv_nsec; }

/* feature greedy: x_i = (-1)^{sum_{k in S} (i/k)%2} */
static unsigned char feat[N+1][N+1];
static unsigned char inS[N+1];
static int fsum[N+1];
static long long apply_feat(void){
  for(int i=1;i<=N;i++) x[i]= (fsum[i]&1)? -1:1;
  recompute(); return E;
}
static void feature_greedy(double budget){
  memset(inS,0,sizeof(inS)); memset(fsum,0,sizeof(fsum));
  long long cur=apply_feat();
  double st=now();
  int improved=1;
  while(improved && now()-st<budget){
    improved=0; long long bd=0; int bk=0;
    for(int k=1;k<=N;k++){
      if(inS[k]) continue;
      for(int i=1;i<=N;i++) fsum[i]+= feat[k][i]?1:-1;
      long long e=apply_feat();
      if(cur-e>bd){ bd=cur-e; bk=k; }
      for(int i=1;i<=N;i++) fsum[i]-= feat[k][i]?1:-1;
    }
    if(bk){ inS[bk]=1; for(int i=1;i<=N;i++) fsum[i]+= feat[bk][i]?1:-1; cur=apply_feat(); improved=1;
      fprintf(stderr,"feat add k=%d E=%lld\n",bk,cur); }
  }
}

int main(int argc,char**argv){
  double timelimit = argc>1? atof(argv[1]) : 20.0;
  if(argc>2) rs = strtoull(argv[2],0,10)*2654435761ULL+12345;
  if(argc>3) T0 = atof(argv[3]); else T0=3.0;
  setup();
  double st=now();
  for(int k=1;k<=N;k++) for(int i=1;i<=N;i++) feat[k][i]=(unsigned char)((i/k)&1);
  feature_greedy(0.25*timelimit);
  memcpy(bestx,x,sizeof(x)); bestE=E; save_best();
  fprintf(stderr,"seed E=%lld\n",E);
  long long it=0;
  while(now()-st < timelimit){
    memcpy(x,bestx,sizeof(x)); recompute();
    int k = 2 + rndn(8);
    for(int j=0;j<k;j++) do_flip(1+rndn(N));
    descent();
    it++;
    save_best();
    if((it&7)==0){
      memcpy(x,bestx,sizeof(x)); recompute();
      double T=T0;
      for(int step=0;step<100000;step++){
        int p=1+rndn(N);
        long long d=delta_flip(p);
        if(d<=0 || (double)rnd()/18446744073709551616.0 < exp(-(double)d/T)) do_flip(p);
        T*=0.99995; if(T<0.05) T=0.05;
      }
      descent(); save_best();
    }
  }
  fprintf(stderr,"bestE=%lld iters=%lld\n",bestE,it);
  return 0;
}
