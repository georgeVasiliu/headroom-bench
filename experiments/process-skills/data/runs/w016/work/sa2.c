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
static inline unsigned long long rnd64(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double rnd01(void){ return (double)(rnd64()>>11)*(1.0/9007199254740992.0); }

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
  int dl=-2*xi;
  for(a=0;a<ndiv[i];a++){
    int d=divs[i][a]; int k=i/d; int *s=&S[off[d]];
    int m;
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

static void greedy(void){
  int improved=1,i;
  while(improved){ improved=0;
    for(i=1;i<=N;i++){ long long de=flip(i);
      if(de<0){ E+=de; improved=1; } else flip(i); }
  }
}

static void anneal(long long iters,double T0,double T1){
  static double acc[4097];
  int tabT=0;
  long long t; double logT0=log(T0),logT1=log(T1);
  for(t=0;t<iters;t++){
    if((t & 1023)==0){
      double T = exp(logT0 + (logT1-logT0)*((double)t/(double)iters));
      if(T<1e-6) T=1e-6;
      int k; for(k=0;k<=4096;k++) acc[k]=exp(-(double)k/T);
      tabT=1;
    }
    int i = 1 + (int)(rnd64()%(unsigned)N);
    long long de = flip(i);
    if(de<=0) E+=de;
    else if(de<=4096 && rnd01()<acc[de]) E+=de;
    else flip(i);
    if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); }
  }
  (void)tabT;
}

int main(int argc,char**argv){
  long long seedv = argc>1? atoll(argv[1]) : 12345;
  long long iters = argc>2? atoll(argv[2]) : 2000000;
  double T0 = argc>3? atof(argv[3]) : 20.0;
  double T1 = argc>4? atof(argv[4]) : 0.05;
  const char*outfn = argc>5? argv[5] : "best.txt";
  int seedmode = argc>6? atoi(argv[6]) : 0;
  const char*infn = argc>7? argv[7] : NULL;
  int rounds = argc>8? atoi(argv[8]) : 0;
  int kick = argc>9? atoi(argv[9]) : 10;
  rs = (unsigned long long)seedv*2654435761ULL + 88172645463325252ULL; if(!rs) rs=1;
  { int i; for(i=0;i<20;i++) rnd64(); }
  init_tables();
  int i;
  if(seedmode==1){ /* (-1)^floor(n*alpha) with alpha=e-2 */
    for(i=1;i<=N;i++){ double v=floor((i-1)*(2.718281828459045-2.0)); x[i]=((long long)v&1)?-1:1; }
  } else if(seedmode==2){ /* golden */
    for(i=1;i<=N;i++){ double v=floor((i-1)*0.6180339887498949); x[i]=((long long)v&1)?-1:1; }
  } else if(seedmode==3 && infn){ /* from file */
    FILE*f=fopen(infn,"r"); int c,k=0;
    while((c=fgetc(f))!=EOF && k<N){ if(c=='+'){x[++k]=1;} else if(c=='-'){x[++k]=-1;} }
    fclose(f);
    for(i=k+1;i<=N;i++) x[i]=1;
  } else { for(i=1;i<=N;i++) x[i]=(rnd64()&1)?1:-1; }
  E = compute_E();
  bestE=E; memcpy(bestx,x,sizeof(x));
  save_best(outfn);
  if(rounds<=0){
    anneal(iters,T0,T1);
    memcpy(x,bestx,sizeof(x)); E=compute_E(); greedy();
    if(E<bestE){bestE=E; memcpy(bestx,x,sizeof(x));}
  } else {
    anneal(iters,T0,T1);
    memcpy(x,bestx,sizeof(x)); E=compute_E(); greedy();
    if(E<bestE){bestE=E; memcpy(bestx,x,sizeof(x));}
    int r;
    for(r=0;r<rounds;r++){
      memcpy(x,bestx,sizeof(x)); E=compute_E();
      int j; for(j=0;j<kick;j++){ int p=1+(int)(rnd64()%N); E+=flip(p); }
      anneal(iters,T0,T1);
      memcpy(x,bestx,sizeof(x)); E=compute_E(); greedy();
      if(E<bestE){bestE=E; memcpy(bestx,x,sizeof(x));}
    }
  }
  memcpy(x,bestx,sizeof(x));
  save_best(outfn);
  printf("best %lld score %lld\n", bestE, 1000000000LL/bestE);
  return 0;
}
