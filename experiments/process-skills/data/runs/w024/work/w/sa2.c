#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#define N 650
static int x[N+1];
static int M[N+1];
static int off[N+2];
static int S[5200];
static int ndiv[N+1];
static int divs[N+1][24];
static int E;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static double rndd(){ return (rnd()>>11)*(1.0/9007199254740992.0);}
static void fillS(){
  for(int d=1;d<=N;d++){ int t=0,o=off[d]; for(int m=1;m<=M[d];m++){ t+=x[m*d]; S[o+m]=t; } }
}
static int initE(){ int e=0; for(int d=1;d<=N;d++){int o=off[d];for(int m=1;m<=M[d];m++) e+=S[o+m]*S[o+m];} return e;}
static inline int delta(int j){
  int s=0,xj=x[j];
  for(int q=0;q<ndiv[j];q++){
    int d=divs[j][q],k=j/d,o=off[d],md=M[d],sumS=0;
    for(int m=k;m<=md;m++) sumS+=S[o+m];
    s += (md-k+1) - xj*sumS;
  }
  return 4*s;
}
static inline void doflip(int j){
  int xj=x[j];
  for(int q=0;q<ndiv[j];q++){
    int d=divs[j][q],k=j/d,o=off[d],md=M[d];
    for(int m=k;m<=md;m++) S[o+m]-=2*xj;
  }
  x[j]=-xj;
}
static void writex(const char*path){
  FILE*f=fopen(path,"w"); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
static int bx[N+1], bestE;
static void consider(const char*path){
  if(E<bestE){ bestE=E; memcpy(bx,x,sizeof(x)); writex(path); }
}
// greedy descent: first-improvement, random order sweeps, until no improvement
static void greedy(int maxsweeps){
  int order[N+1]; for(int i=1;i<=N;i++) order[i]=i;
  for(int sw=0; sw<maxsweeps; sw++){
    for(int i=N;i>1;i--){ int k=1+(int)(rnd()%(unsigned)i); int t=order[i];order[i]=order[k];order[k]=t; }
    int improved=0;
    for(int i=1;i<=N;i++){ int j=order[i]; int dd=delta(j); if(dd<0){ doflip(j); E+=dd; improved=1; } }
    if(!improved) break;
  }
}
static double T0,T1;
double gT;
static void anneal(long iters){
  double lr=log(T1/T0);
  for(long it=0;it<iters;it++){
    if((it&255)==0){ gT=T0*exp(lr*(double)it/iters); }
    int j=1+(int)(rnd()%(unsigned)N);
    int dd=delta(j);
    if(dd<=0 || rndd()<exp(-dd/gT)){ doflip(j); E+=dd; }
  }
}
int main(int argc,char**argv){
  rs = argc>1?strtoull(argv[1],0,10):12345; if(!rs) rs=88172645463325252ULL;
  int mode = argc>2?atoi(argv[2]):0;
  const char*outpath = argc>3?argv[3]:"gbest.txt";
  double tlimit = argc>4?atof(argv[4]):30.0;
  long aiter = argc>5?atol(argv[5]):2000000;
  int perturb = argc>6?atoi(argv[6]):8;
  T0 = argc>7?atof(argv[7]):2.0; T1 = argc>8?atof(argv[8]):0.15;
  for(int d=1;d<=N;d++) M[d]=N/d;
  off[1]=0; for(int d=1;d<=N;d++) off[d+1]=off[d]+M[d]+1;
  for(int j=1;j<=N;j++){ ndiv[j]=0; for(int d=1;d<=j;d++) if(j%d==0) divs[j][ndiv[j]++]=d; }
  if(mode==1){
    int spf[N+1]; for(int i=0;i<=N;i++) spf[i]=i;
    for(int i=2;i*i<=N;i++) if(spf[i]==i) for(int j=i*i;j<=N;j+=i) if(spf[j]==j) spf[j]=i;
    int lam[N+1]; lam[1]=1; for(int m=2;m<=N;m++) lam[m]=-lam[m/spf[m]];
    for(int i=1;i<=N;i++) x[i]=lam[i];
  } else if(mode==2){ for(int i=1;i<=N;i++){ int pc=__builtin_popcount(i); x[i]=(pc&1)?-1:1; } }
  else if(mode==3){ FILE*f=fopen(argv[9],"r"); int c,i=1; while((c=fgetc(f))!=EOF&&i<=N){ if(c=='+') x[i++]=1; else if(c=='-') x[i++]=-1;} fclose(f); }
  else { for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1; }
  fillS(); E=initE(); bestE=E; memcpy(bx,x,sizeof(x)); writex(outpath);
  greedy(200); consider(outpath);
  clock_t start=clock();
  long rounds=0;
  while((double)(clock()-start)/CLOCKS_PER_SEC < tlimit){
    // restore best, perturb, anneal, greedy
    memcpy(x,bx,sizeof(x)); fillS(); E=bestE;
    for(int p=0;p<perturb;p++){ int j=1+(int)(rnd()%(unsigned)N); int dd=delta(j); doflip(j); E+=dd; }
    anneal(aiter);
    greedy(200);
    consider(outpath);
    rounds++;
    if(bestE==0) break;
  }
  printf("seed %llu mode %d best %d rounds %ld time %.2f\n",rs,mode,bestE,rounds,(double)(clock()-start)/CLOCKS_PER_SEC);
  return 0;
}
