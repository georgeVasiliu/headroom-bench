#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <limits.h>

#ifndef N
#define N 178
#endif

static int a[N], C[N], best_a[N];
static long long E, bestE;
static unsigned long long rs = 88172645463325252ULL;
static inline unsigned long long xr(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (xr()>>11)*(1.0/9007199254740992.0); }
static int dbuf[N];
static char fname[256];

static void computeE(void){
  E=0;
  for(int k=1;k<N;k++){ int c=0; for(int i=0;i+k<N;i++) c+=a[i]*a[i+k]; C[k]=c; E+=(long long)c*c; }
}
static void save_best(long long be){
  FILE *f=fopen(fname,"w");
  for(int i=0;i<N;i++) fputc(best_a[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
  fprintf(stderr,"best E=%lld score=%lld\n",be,15842000000LL/be);
}
static inline long long delta_single(int p){
  int ap=a[p]; long long de=0;
  for(int k=1;k<N;k++){
    int s=0; int i1=p+k, i2=p-k;
    if(i1<N) s+=a[i1];
    if(i2>=0) s+=a[i2];
    int d=-2*ap*s;
    dbuf[k]=d;
    de += 2LL*C[k]*d + (long long)d*d;
  }
  return de;
}
static inline void flip_single(int p){
  long long de=delta_single(p);
  for(int k=1;k<N;k++) C[k]+=dbuf[k];
  a[p]=-a[p]; E+=de;
}
static double tnow(void){ return (double)clock()/CLOCKS_PER_SEC; }

static int order[N];
static void descend(void){
  int improved=1;
  while(improved){
    improved=0;
    for(int i=N-1;i>0;i--){ int j=(int)(xr()%(unsigned)(i+1)); int t=order[i]; order[i]=order[j]; order[j]=t; }
    for(int i=0;i<N;i++){
      int p=order[i];
      if(delta_single(p)<0){ flip_single(p); improved=1; }
    }
  }
}

int main(int argc,char**argv){
  int alg = argc>1? atoi(argv[1]) : 0;
  rs = argc>2? strtoull(argv[2],0,10) : 999;
  double tlim = argc>3? atof(argv[3]) : 10.0;
  int tmin = argc>4? atoi(argv[4]) : 5;
  int tmax = argc>5? atoi(argv[5]) : 20;
  int w = argc>6? atoi(argv[6]) : 12;
  snprintf(fname,sizeof fname,"%s",argc>8?argv[8]:"opt.txt");
  const char* initf = argc>7?argv[7]:"";
  /* read initial */
  {
    FILE *f = initf[0]? fopen(initf,"r") : NULL;
    int n=0;
    if(f){ int ch; while((ch=fgetc(f))!=EOF){ if(ch=='+'){a[n++]=1;} else if(ch=='-'){a[n++]=-1;} if(n>=N) break; } fclose(f); }
    while(n<N){ a[n++]=(xr()&1)?1:-1; }
  }
  computeE();
  for(int i=0;i<N;i++) order[i]=i;
  bestE=E; memcpy(best_a,a,sizeof a); save_best(bestE);
  double start=tnow();
  long long iter=0, lastimp=0;

  if(alg==0){ /* tabu */
    static int tabu[N]; memset(tabu,0,sizeof tabu);
    while(1){
      if((iter&63)==0 && tnow()-start>tlim) break;
      if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); save_best(bestE); lastimp=iter; }
      long long bd=LLONG_MAX; int bj=-1;
      for(int j=0;j<N;j++){
        long long de=delta_single(j);
        if(tabu[j]>iter && E+de>=bestE) continue;
        if(de<bd){ bd=de; bj=j; }
      }
      if(bj<0){ continue; }
      flip_single(bj);
      tabu[bj]=iter+tmin+(int)(xr()%(unsigned)(tmax-tmin+1));
      iter++;
      if(iter-lastimp>200000){ /* kick */
        lastimp=iter;
        memcpy(a,best_a,sizeof a); computeE();
        int k=3+(int)(xr()%6);
        for(int t=0;t<k;t++) flip_single((int)(xr()%(unsigned)N));
        memset(tabu,0,sizeof tabu);
      }
    }
  } else if(alg==1){ /* LNS */
    int nsub=1<<w; int vars[32]; int a0[N],C0[N]; long long E0;
    long long nowin=0;
    double acc = argc>9? atof(argv[9]) : 0.02;
    while(1){
      if((iter&15)==0 && tnow()-start>tlim) break;
      iter++;
      for(int i=0;i<w;i++){
        int ok; do{ ok=1; int v=(int)(xr()%(unsigned)N); for(int t=0;t<i;t++) if(vars[t]==v){ok=0;break;} vars[i]=v; }while(!ok);
      }
      memcpy(a0,a,sizeof a); memcpy(C0,C,sizeof C); E0=E;
      long long winBest=E0; unsigned bestmask=0;
      for(int t=1;t<nsub;t++){
        int b=__builtin_ctz(t);
        flip_single(vars[b]);
        if(E<winBest){ winBest=E; bestmask=(unsigned)t; }
      }
      memcpy(a,a0,sizeof a); memcpy(C,C0,sizeof C); E=E0;
      unsigned g=bestmask^(bestmask>>1);
      for(int b=0;b<w;b++) if(g>>b&1) flip_single(vars[b]);
      if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); save_best(bestE); nowin=0; }
      else if(E>E0 && urand()>=acc){ memcpy(a,a0,sizeof a); memcpy(C,C0,sizeof C); E=E0; }
      nowin++;
      if(nowin>3000){ nowin=0; int k=2+(int)(xr()%5);
        for(int t=0;t<k;t++) flip_single((int)(xr()%(unsigned)N));
        if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); save_best(bestE); } }
    }
  } else { /* SAW */
    static unsigned long long vis[1<<17];
    descend();
    if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); save_best(bestE); }
    int a0[N],C0[N]; long long E0;
    while(1){
      if((iter&63)==0 && tnow()-start>tlim) break;
      iter++;
      memcpy(a0,a,sizeof a); memcpy(C0,C,sizeof C); E0=E;
      flip_single((int)(xr()%(unsigned)N));
      descend();
      unsigned long long h=1469598103934665603ULL;
      for(int i=0;i<N;i++){ h^=(unsigned long long)(a[i]>0); h*=1099511628211ULL; }
      unsigned idx=(unsigned)(h>>20)&((1<<17)-1);
      if(vis[idx]==h){ memcpy(a,a0,sizeof a); memcpy(C,C0,sizeof C); E=E0; }
      else { vis[idx]=h; if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); save_best(bestE); } }
    }
  }
  if(E<bestE){ bestE=E; memcpy(best_a,a,sizeof a); save_best(bestE); }
  fprintf(stderr,"final bestE=%lld iters=%lld\n",bestE,iter);
  return 0;
}
