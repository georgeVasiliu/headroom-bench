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

static int computeE(){
  int e=0;
  for(int d=1;d<=N;d++){
    int t=0;
    for(int i=d;i<=N;i+=d){ t+=x[i]; e+=t*t; }
  }
  return e;
}
static void fillS(){
  for(int d=1;d<=N;d++){
    int t=0; int o=off[d];
    for(int m=1;m<=M[d];m++){ t+=x[m*d]; S[o+m]=t; }
  }
}
static int initE(){
  int e=0;
  for(int d=1;d<=N;d++){ int o=off[d]; for(int m=1;m<=M[d];m++) e+=S[o+m]*S[o+m]; }
  return e;
}
static inline int delta(int j){
  int s=0; int xj=x[j];
  for(int q=0;q<ndiv[j];q++){
    int d=divs[j][q]; int k=j/d; int o=off[d]; int md=M[d];
    int cnt=md-k+1; int sumS=0;
    for(int m=k;m<=md;m++) sumS+=S[o+m];
    s += cnt - xj*sumS;
  }
  return 4*s;
}
static inline void doflip(int j){
  int xj=x[j];
  for(int q=0;q<ndiv[j];q++){
    int d=divs[j][q]; int k=j/d; int o=off[d]; int md=M[d];
    for(int m=k;m<=md;m++) S[o+m]-=2*xj;
  }
  x[j]=-xj;
}
static void writebest(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
int main(int argc,char**argv){
  rs = argc>1?strtoull(argv[1],0,10):12345;
  if(!rs) rs=88172645463325252ULL;
  int seedmode = argc>2?atoi(argv[2]):0; // 0 random,1 liouville,2 tm,3 chi,4 alt,5 file
  double T0 = argc>3?atof(argv[3]):2.0;
  double T1 = argc>4?atof(argv[4]):0.2;
  long iters = argc>5?atol(argv[5]):20000000;
  for(int d=1;d<=N;d++){ M[d]=N/d; }
  off[1]=0; for(int d=1;d<=N;d++) off[d+1]=off[d]+M[d]+1;
  for(int j=1;j<=N;j++){ ndiv[j]=0; for(int d=1;d<=j;d++) if(j%d==0) divs[j][ndiv[j]++]=d; }
  // init
  if(seedmode==0){ for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1; }
  else if(seedmode==1){ // liouville
    int spf[N+1]; for(int i=0;i<=N;i++) spf[i]=i;
    for(int i=2;i*i<=N;i++) if(spf[i]==i) for(int j=i*i;j<=N;j+=i) if(spf[j]==j) spf[j]=i;
    int lam[N+1]; lam[1]=1; for(int m=2;m<=N;m++) lam[m]=-lam[m/spf[m]];
    for(int i=1;i<=N;i++) x[i]=lam[i];
  } else if(seedmode==2){ for(int i=1;i<=N;i++){ int pc=__builtin_popcount(i); x[i]=(pc&1)?-1:1; } }
  else if(seedmode==4){ for(int i=1;i<=N;i++) x[i]=(i&1)?1:-1; }
  else if(seedmode==5){ FILE*f=fopen(argv[6],"r"); int c,i=1; while((c=fgetc(f))!=EOF&&i<=N){ if(c=='+') x[i++]=1; else if(c=='-') x[i++]=-1; } fclose(f);}
  else { for(int i=1;i<=N;i++) x[i]=(rnd()&1)?1:-1; }
  fillS(); E=initE();
  int bestE=E; int bestx[N+1]; memcpy(bestx,x,sizeof(x));
  char bestpath[256]; sprintf(bestpath,"best_%llu_%d.txt",rs,seedmode);
  writebest(bestpath);
  double T=T0;
  for(long it=0; it<iters; it++){
    if((it&1023)==0){ T = T0*pow(T1/T0, (double)it/iters); }
    int j=1+(int)(rnd()%(unsigned)N);
    int dd=delta(j);
    if(dd<=0 || rndd()<exp(-dd/T)){
      doflip(j); E+=dd;
      if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); if(bestE< (argc>7?atoi(argv[7]):1000000000)){ memcpy(x,bestx,sizeof(x)); writebest(bestpath); memcpy(x,bestx,sizeof(x)); } }
    }
  }
  printf("seed %llu mode %d best %d\n",rs,seedmode,bestE);
  // restore best and write
  memcpy(x,bestx,sizeof(x)); writebest(bestpath);
  return 0;
}
