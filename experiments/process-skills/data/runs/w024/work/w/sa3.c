#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
#define N 650
static int x[N+1],M[N+1],off[N+2],S[5200],ndiv[N+1],divs[N+1][24];
static int E;
static unsigned long long rs;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs;}
static double rndd(){ return (rnd()>>11)*(1.0/9007199254740992.0);}
static void fillS(){ for(int d=1;d<=N;d++){ int t=0,o=off[d]; for(int m=1;m<=M[d];m++){ t+=x[m*d]; S[o+m]=t; } } }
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
static void writex(const char*path){ FILE*f=fopen(path,"w"); for(int i=1;i<=N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
static int bx[N+1],bestE;
static void greedy(int maxsweeps){
  int order[N+1]; for(int i=1;i<=N;i++) order[i]=i;
  for(int sw=0; sw<maxsweeps; sw++){
    for(int i=N;i>1;i--){ int k=1+(int)(rnd()%(unsigned)i); int t=order[i];order[i]=order[k];order[k]=t; }
    int improved=0;
    for(int i=1;i<=N;i++){ int j=order[i]; int dd=delta(j); if(dd<0){ doflip(j); E+=dd; improved=1; } }
    if(!improved) break;
  }
}
int main(int argc,char**argv){
  rs=argc>1?strtoull(argv[1],0,10):12345; if(!rs) rs=88172645463325252ULL;
  const char*outpath=argc>2?argv[2]:"inc.txt";
  double tlimit=argc>3?atof(argv[3]):20.0;
  int pmax=argc>4?atoi(argv[4]):2;
  int dev=argc>5?atoi(argv[5]):0;
  const char*inpath=argc>6?argv[6]:"inc.txt";
  for(int d=1;d<=N;d++) M[d]=N/d;
  off[1]=0; for(int d=1;d<=N;d++) off[d+1]=off[d]+M[d]+1;
  for(int j=1;j<=N;j++){ ndiv[j]=0; for(int d=1;d<=j;d++) if(j%d==0) divs[j][ndiv[j]++]=d; }
  { FILE*f=fopen(inpath,"r"); int c,i=1; while((c=fgetc(f))!=EOF&&i<=N){ if(c=='+') x[i++]=1; else if(c=='-') x[i++]=-1;} fclose(f); if(i!=N+1){ fprintf(stderr,"bad input\n"); return 1;} }
  fillS(); E=initE(); bestE=E; memcpy(bx,x,sizeof(x)); writex(outpath);
  greedy(300); if(E<bestE){bestE=E;memcpy(bx,x,sizeof(x));writex(outpath);}
  fprintf(stderr,"start E=%d\n",bestE);
  clock_t start=clock(); long rounds=0, imps=1;
  int curE=bestE;
  while((double)(clock()-start)/CLOCKS_PER_SEC < tlimit){
    // perturb from current
    int k=1+(int)(rnd()%(unsigned)pmax);
    for(int p=0;p<k;p++){ int j=1+(int)(rnd()%(unsigned)N); int dd=delta(j); doflip(j); E+=dd; }
    greedy(300);
    curE=E;
    if(curE<bestE){ bestE=curE; memcpy(bx,x,sizeof(x)); writex(outpath); imps++; }
    if(curE>bestE+dev){ memcpy(x,bx,sizeof(x)); fillS(); E=bestE; curE=bestE; }
    rounds++;
  }
  printf("seed %llu best %d rounds %ld imps %ld time %.2f\n",rs,bestE,rounds,imps,(double)(clock()-start)/CLOCKS_PER_SEC);
  return 0;
}
