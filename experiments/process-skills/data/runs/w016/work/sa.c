#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define N 650
static int L[N+1], off[N+1];
static int *S;
static int x[N+1];
static int ndiv[N+1];
static int divs[N+1][40];
static long long E;

static unsigned long long rs;
static inline unsigned long long rnd64(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rnd01(){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0); }

static void init_tables(void){
  int d,i,total=0;
  for(d=1;d<=N;d++){ L[d]=N/d; off[d]=total; total+=L[d]; }
  S=malloc(sizeof(int)*total);
  for(i=1;i<=N;i++) ndiv[i]=0;
  for(d=1;d<=N;d++) for(i=d;i<=N;i+=d) divs[i][ndiv[i]++]=d;
}

static long long compute_E(void){
  long long e=0; int d,m,t;
  for(d=1;d<=N;d++){ t=0; int *s=&S[off[d]];
    for(m=1;m<=L[d];m++){ t+=x[m*d]; s[m-1]=t; e+=(long long)t*t; } }
  return e;
}

static inline long long flip(int i){
  int xi=x[i]; long long de=0; int a;
  for(a=0;a<ndiv[i];a++){
    int d=divs[i][a]; int k=i/d; int *s=&S[off[d]];
    int m; int dl=-2*xi;
    for(m=k;m<=L[d];m++){ int v=s[m-1]; de += 2*(long long)dl*v + (long long)dl*dl; s[m-1]=v+dl; }
  }
  x[i]=-xi;
  return de;
}

static long long bestE;
static int bestx[N+1];

static void save_best(const char*fn){
  FILE*f=fopen(fn,"w");
  int i; for(i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}

/* seed modes */
static void seed(int mode){
  int i;
  if(mode==0){ for(i=1;i<=N;i++) x[i]= (rnd64()&1)?1:-1; }
  else if(mode==1){ /* period p pattern */
    int p = mode; (void)p;
  }
}

int main(int argc,char**argv){
  long long seedv = argc>1? atoll(argv[1]) : 12345;
  long long iters = argc>2? atoll(argv[2]) : 2000000;
  double T0 = argc>3? atof(argv[3]) : 20.0;
  double T1 = argc>4? atof(argv[4]) : 0.05;
  const char*outfn = argc>5? argv[5] : "best.txt";
  int seedmode = argc>6? atoi(argv[6]) : 0;
  rs = seedv*2654435761ULL + 88172645463325252ULL; if(!rs) rs=1;
  { int i; for(i=0;i<20;i++) rnd64(); }
  init_tables();
  int i;
  if(seedmode==0){ for(i=1;i<=N;i++) x[i]=(rnd64()&1)?1:-1; }
  else if(seedmode>=2 && seedmode<=40){ /* period seedmode pattern random */
    int p=seedmode; int pat[64]; for(i=0;i<p;i++) pat[i]=(rnd64()&1)?1:-1;
    for(i=1;i<=N;i++) x[i]=pat[(i-1)%p];
  }
  E = compute_E();
  bestE=E; memcpy(bestx,x,sizeof(x));
  save_best(outfn);
  long long t;
  double logT0=log(T0), logT1=log(T1);
  for(t=0;t<iters;t++){
    double T = exp(logT0 + (logT1-logT0)*((double)t/(double)iters));
    int i = 1 + (int)(rnd64()%N);
    long long de = flip(i);
    if(de<=0){ E+=de; }
    else {
      if(rnd01() < exp(-(double)de/T)) E+=de;
      else flip(i);
    }
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save_best(outfn); }
  }
  /* final greedy descent */
  int improved=1;
  while(improved){
    improved=0;
    for(i=1;i<=N;i++){
      long long de=flip(i);
      if(de<0){ E+=de; improved=1; if(E<bestE){bestE=E; memcpy(bestx,x,sizeof(x)); save_best(outfn);} }
      else flip(i);
    }
  }
  if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); save_best(outfn); }
  printf("best %lld  E %lld  score %lld\n", bestE, E, 1000000000LL/bestE);
  return 0;
}
