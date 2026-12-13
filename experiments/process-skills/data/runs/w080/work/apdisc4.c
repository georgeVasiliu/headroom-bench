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
/* exhaustive best subset of S of size k (Gray code) */
static int Sp[20], kk;
static long long dp_[20], dl_[20];
static int Mg[20][20];
static long long g_[20];
static int inT[20];
static long long bestDelta; static unsigned bestMask;
static void subsetscan(int k){
  kk=k;
  for(int j=0;j<k;j++){ Sp[j]=1+rndn(N); dp_[j]=delta_flip(Sp[j]); dl_[j]=-2*x[Sp[j]]; }
  for(int i=0;i<k;i++) for(int j=0;j<k;j++) Mg[i][j]=A[Sp[i]][Sp[j]];
  for(int j=0;j<k;j++){ g_[j]=0; inT[j]=0; }
  long long cur=0; unsigned mask=0;
  bestDelta=0; bestMask=0;
  unsigned total=1u<<k;
  for(unsigned s=1;s<total;s++){
    int j=__builtin_ctz(s);
    if(!inT[j]){
      cur += dp_[j] + 2LL*dl_[j]*g_[j];
      inT[j]=1; mask|=1u<<j;
      for(int i=0;i<k;i++) g_[i] += dl_[j]*Mg[j][i];
    } else {
      inT[j]=0; mask&=~(1u<<j);
      for(int i=0;i<k;i++) g_[i] -= dl_[j]*Mg[j][i];
      cur -= dp_[j] + 2LL*dl_[j]*g_[j];
    }
    if(cur<bestDelta){ bestDelta=cur; bestMask=mask; }
  }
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
  fprintf(stderr,"after d1d2 E=%lld t=%.2f\n",bestE,now()-st);
  long long it=0, acc=0;
  while(now()-st < timelimit){
    memcpy(x,bestx,sizeof(x)); recompute();
    /* subset exhaustive moves */
    int rounds = 1 + rndn(3);
    for(int r=0;r<rounds;r++){
      int k = (rnd()%4==0)? 16 : 12;
      subsetscan(k);
      if(bestDelta<0){
        for(int j=0;j<kk;j++) if(bestMask>>j&1) do_flip(Sp[j]);
        descent1(); acc++;
      }
      save_best();
    }
    it++;
    if((it%3)==0){ descent2(0.3); descent1(); save_best(); }
    if((it%40)==0){
      memcpy(x,bestx,sizeof(x)); recompute();
      double T=T0; int steps = 100000+rndn(100000);
      for(int step=0;step<steps;step++){
        int p=1+rndn(N);
        long long d=delta_flip(p);
        if(d<=0 || (double)rnd()/18446744073709551616.0 < exp(-(double)d/T)) do_flip(p);
        T*=0.9999; if(T<0.05) T=0.05;
      }
      descent1(); save_best(); descent2(0.3); descent1(); save_best();
    }
  }
  fprintf(stderr,"bestE=%lld iters=%lld acc=%lld\n",bestE,it,acc);
  return 0;
}
