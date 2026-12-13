#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int x[N+1];
static int *S; static int off[N+2]; static int Ld[N+2];
static int divs[N+2][26]; static int ndiv[N+2];
static long long E;
static int W[N+2][N+2];
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xr(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline double urand(){ return (xr()>>11)*(1.0/9007199254740992.0); }
static void build(){
  int tot=0;
  for(int d=1;d<=N;d++){ Ld[d]=N/d; off[d]=tot; tot+=Ld[d]+1; }
  S=malloc(sizeof(int)*tot);
  for(int v=1;v<=N;v++){ ndiv[v]=0; for(int d=1;d*d<=v;d++) if(v%d==0){ divs[v][ndiv[v]++]=d; if(d!=v/d) divs[v][ndiv[v]++]=v/d; } }
  for(int d=1;d<=N;d++){ for(int a=d;a<=N;a+=d) for(int b=d;b<=N;b+=d){ int mx=a>b?a:b; W[a][b]+=Ld[d]+1-mx/d; } }
}
static void recompute(){
  E=0;
  for(int d=1;d<=N;d++){ int t=0; int *s=S+off[d]; s[0]=0;
    for(int m=1;m<=Ld[d];m++){ t+=x[d*m]; s[m]=t; E+=(long long)t*t; } }
}
static inline long long deltaof(int p){
  int xp=x[p]; long long delta=0;
  for(int i=0;i<ndiv[p];i++){ int d=divs[p][i]; int k=p/d; int L=Ld[d]; int *s=S+off[d];
    int ts=0; for(int m=k;m<=L;m++) ts+=s[m];
    delta += -4LL*xp*ts + 4LL*(L-k+1); }
  return delta;
}
static inline void apply(int p){
  int xp=x[p];
  for(int i=0;i<ndiv[p];i++){ int d=divs[p][i]; int k=p/d; int L=Ld[d]; int *s=S+off[d];
    int sub=2*xp; for(int m=k;m<=L;m++) s[m]-=sub; }
  x[p]=-xp;
}
static void flip(int p){ E+=deltaof(p); apply(p); }
static long long d1[N+2];
// steepest descent with 1-opt and 2-opt
static void steep(){
  for(;;){
    for(int p=1;p<=N;p++) d1[p]=deltaof(p);
    long long best=d1[1]; int bp=1,bq=0;
    for(int p=2;p<=N;p++) if(d1[p]<best){best=d1[p];bp=p;}
    for(int p=1;p<N;p++) for(int q=p+1;q<=N;q++){
      long long d=d1[p]+d1[q]+8LL*W[p][q]*x[p]*x[q];
      if(d<best){best=d;bp=p;bq=q;}
    }
    if(best>=0) break;
    apply(bp); E+=d1[bp];
    if(bq){ apply(bq); E+=d1[bq]+8LL*W[bp][bq]*x[bp]*x[bq]; }
  }
}
static long long bestE; static int bestx[N+1];
static void saverec(){
  if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x));
    FILE*f=fopen("polish_best.txt","w"); for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
}
int main(int argc,char**argv){
  build();
  long long seed=argc>1?atoll(argv[1]):1; rngs^=(unsigned long long)seed*2654435761ULL;
  const char* f0=argc>2?argv[2]:"beam_best.txt";
  int ilsit=argc>3?atoi(argv[3]):0;
  int kmax=argc>4?atoi(argv[4]):5;
  FILE*f=fopen(f0,"r"); int c,i=1; while((c=fgetc(f))!=EOF&&i<=N){ if(c=='+')x[i++]=1; else if(c=='-')x[i++]=-1; } fclose(f);
  recompute(); bestE=1LL<<60;
  steep(); saverec(); fprintf(stderr,"after steep %lld\n",E);
  for(int it=0;it<ilsit;it++){
    memcpy(x,bestx,sizeof(x));
    int k=1+(int)(urand()*kmax); if(k>kmax)k=kmax;
    for(int q=0;q<k;q++){ int p=1+(int)(urand()*N); if(p>N)p=N; x[p]=-x[p]; }
    recompute(); steep(); saverec();
  }
  printf("BEST %lld\n",bestE);
  return 0;
}
