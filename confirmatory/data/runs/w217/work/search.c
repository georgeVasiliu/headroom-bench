#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
#define W (N+1)

static int64_t A[W*W];
static int64_t diagv[W];
static int64_t g[W], delta[W];
static int8_t x[W], bestx[W], curx[W];
static int64_t E, bestE, curE;
static uint64_t rs;

static inline uint32_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (uint32_t)(rs>>32); }
static inline double rndd(void){ return (rnd()>>8)*(1.0/16777216.0); }

static void recompute(void){
  for(int i=1;i<=N;i++){
    const int64_t*row=&A[(size_t)i*W]; int64_t t=0;
    for(int j=1;j<=N;j++) t+=row[j]*x[j];
    g[i]=t;
  }
  E=0; for(int i=1;i<=N;i++) E+=x[i]*g[i];
  for(int i=1;i<=N;i++) delta[i]=-4*x[i]*g[i]+4*diagv[i];
}

static inline void flip(int i){
  int64_t xi=x[i];
  E+=delta[i];
  x[i]=(int8_t)(-xi);
  const int64_t*row=&A[(size_t)i*W];
  for(int j=1;j<=N;j++){
    g[j]-=2*xi*row[j];
    delta[j]=-4*x[j]*g[j]+4*diagv[j];
  }
}

static void savebest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f);
  fclose(f);
}
static inline void tryimprove(const char*path){
  if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); savebest(path); }
}

static void descend(void){
  for(;;){
    int64_t bd=0; int cnt=0, pick=0;
    for(int i=1;i<=N;i++){
      if(delta[i]<bd){ bd=delta[i]; cnt=1; pick=i; }
      else if(delta[i]==bd && bd<0){ cnt++; if(rnd()%cnt==0) pick=i; }
    }
    if(bd>=0) return;
    flip(pick);
  }
}

/* best 2-flip move; returns delta (0 or positive means none improving) */
static int64_t best2(int*bi,int*bj){
  int64_t bd=0; *bi=0; *bj=0;
  for(int i=1;i<=N;i++){
    int64_t di=delta[i], xi2=2*x[i];
    const int64_t*row=&A[(size_t)i*W];
    for(int j=i+1;j<=N;j++){
      int64_t v=di+delta[j]+8*xi2*x[j]*row[j];
      if(v<bd){ bd=v; *bi=i; *bj=j; }
    }
  }
  return bd;
}
static void descend2(void){
  for(;;){
    descend();
    int i,j; int64_t v=best2(&i,&j);
    if(v>=0) return;
    flip(i); flip(j);
  }
}

int main(int argc,char**argv){
  uint64_t seed = argc>1?strtoull(argv[1],0,10):12345;
  int mode = argc>2?atoi(argv[2]):2;
  double tlim = argc>3?atof(argv[3]):30.0;
  const char*out = argc>4?argv[4]:"best.txt";
  const char*init = (argc>5 && strcmp(argv[5],"-"))?argv[5]:0;
  int p1 = argc>6?atoi(argv[6]):2;
  int p2 = argc>7?atoi(argv[7]):25;
  int p3 = argc>8?atoi(argv[8]):0;
  int p4 = argc>9?atoi(argv[9]):0;
  rs = seed*2654435761ULL+88172645463325252ULL;
  if(!rs) rs=12345;
  for(int k=0;k<20;k++) rnd();

  FILE*f=fopen("Abin","rb");
  if(!f){printf("no Abin\n");return 1;}
  if(fread(A,8,(size_t)W*W,f)!=(size_t)W*W){printf("short\n");return 1;}
  fclose(f);
  for(int i=1;i<=N;i++) diagv[i]=A[(size_t)i*W+i];

  if(init){
    FILE*fi=fopen(init,"r");
    int c,k=1;
    while((c=fgetc(fi))!=EOF && k<=N){ if(c=='+') x[k++]=1; else if(c=='-') x[k++]=-1; }
    fclose(fi);
    if(k<=N){printf("bad init\n");return 1;}
  } else {
    for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1;
  }
  x[0]=0;
  recompute();
  bestE=E; memcpy(bestx,x,sizeof(x)); savebest(out);

  clock_t t0=clock();
  double elapsed=0;
  long long iters=0;
  static int tabu[W];

  if(mode==1){
    long long it=0, lastimp=0;
    while(1){
      it++;
      int64_t bd=INT64_MAX; int bi=-1;
      for(int i=1;i<=N;i++){
        if(tabu[i]>it) { if(E+delta[i]>=bestE) continue; }
        if(delta[i]<bd){ bd=delta[i]; bi=i; }
      }
      if(bi<0) bi=1+rnd()%N;
      flip(bi);
      tabu[bi]=it+p1+rnd()%(p2-p1+1);
      iters++;
      if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); savebest(out); lastimp=it; }
      if(it-lastimp> (long long)(p3*N)){
        memcpy(x,bestx,sizeof(x)); recompute();
        int k=5+rnd()%40;
        for(int t=0;t<k;t++) flip(1+rnd()%N);
        memset(tabu,0,sizeof(tabu));
        lastimp=it;
      }
      if((it&1023)==0){
        elapsed=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(elapsed>tlim) break;
      }
    }
  } else {
    /* ILS: p1..p2 kick size, p3: 0=random spins 1=contiguous block 2=random spins among top-delta, p4: use 2opt */
    if(p4) descend2(); else descend();
    while(1){
      tryimprove(out);
      memcpy(x,bestx,sizeof(x)); recompute();
      int k=p1+rnd()%(p2-p1+1);
      if(p3==1){
        int a=1+rnd()%(N-1); int b=a+k; if(b>N) b=N;
        for(int t=a;t<=b;t++) flip(t);
      } else {
        for(int t=0;t<k;t++) flip(1+rnd()%N);
      }
      if(p4) descend2(); else descend();
      iters++;
      if((iters&127)==0){
        elapsed=(double)(clock()-t0)/CLOCKS_PER_SEC;
        if(elapsed>tlim) break;
      }
    }
  }
  if(p4) descend2(); else descend();
  tryimprove(out);
  printf("best %lld iters %lld time %.1f\n",(long long)bestE,iters,elapsed);
  return 0;
}
