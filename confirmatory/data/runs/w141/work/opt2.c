#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 650
static int x[N+1], xtmp[N+1];
static int *S; static int off[N+2]; static int Ld[N+2];
static int divs[N+2][26]; static int ndiv[N+2];
static long long E;
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long xr(){ rngs^=rngs<<13; rngs^=rngs>>7; rngs^=rngs<<17; return rngs; }
static inline double urand(){ return (xr()>>11)*(1.0/9007199254740992.0); }
static int perm[N+1];
static void build(){
  int tot=0;
  for(int d=1;d<=N;d++){ Ld[d]=N/d; off[d]=tot; tot+=Ld[d]+1; }
  S=malloc(sizeof(int)*tot);
  for(int v=1;v<=N;v++){ ndiv[v]=0; for(int d=1;d*d<=v;d++) if(v%d==0){ divs[v][ndiv[v]++]=d; if(d!=v/d) divs[v][ndiv[v]++]=v/d; } }
  for(int i=1;i<=N;i++) perm[i]=i;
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
static void descent(){
  int improved=1;
  while(improved){ improved=0;
    for(int i=N;i>1;i--){ int j=1+(int)(urand()*i); if(j>i)j=i; int tmp=perm[i];perm[i]=perm[j];perm[j]=tmp; }
    for(int t=1;t<=N;t++){ int p=perm[t]; long long d=deltaof(p); if(d<0){ apply(p); E+=d; improved=1; } }
  }
}
static long long bestE; static int bestx[N+1];
static void saverec(){
  if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x));
    FILE*f=fopen("opt_best.txt","w"); for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
    fprintf(stderr,"best %lld\n",E); }
}
static void rgreedy(double noise, double rndp){
  int t[N+1]; for(int d=1;d<=N;d++) t[d]=0;
  for(int i=1;i<=N;i++){
    double A=0; for(int j=0;j<ndiv[i];j++) A+=t[divs[i][j]];
    if(noise) A += noise*(urand()-0.5);
    int xi; if(rndp && urand()<rndp) xi = (urand()<0.5)?1:-1;
    else xi = (A>0)?-1:((A<0)?1:((urand()<0.5)?1:-1));
    x[i]=xi; for(int j=0;j<ndiv[i];j++) t[divs[i][j]]+=xi;
  }
}
int main(int argc,char**argv){
  build();
  long long seed = argc>1?atoll(argv[1]):1;
  rngs ^= (unsigned long long)seed*2654435761ULL;
  int rounds = argc>2?atoi(argv[2]):1000;   // greedy restarts
  int ilsit = argc>3?atoi(argv[3]):0;       // ILS iterations
  int kmax  = argc>4?atoi(argv[4]):6;       // perturbation size
  double Tacc = argc>5?atof(argv[5]):0.0;   // acceptance temp for worse
  double noise = argc>6?atof(argv[6]):0.0;
  bestE=1LL<<60;
  // phase 1: greedy restarts
  for(int r=0;r<rounds;r++){
    rgreedy(noise,0.0);
    recompute(); descent(); saverec();
  }
  // phase 2: ILS on best
  for(int it=0; it<ilsit; it++){
    memcpy(x,bestx,sizeof(x));
    int k=1+(int)(urand()*kmax); if(k>kmax)k=kmax;
    for(int q=0;q<k;q++){ int p=1+(int)(urand()*N); if(p>N)p=N; x[p]=-x[p]; }
    recompute(); descent();
    if(E<bestE) saverec();
  }
  printf("BEST %lld\n",bestE);
  return 0;
}
