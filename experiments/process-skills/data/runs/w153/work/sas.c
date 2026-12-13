#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static int A[N][N];
static int Ac[N][N];
static int Adiag[N];
static int xi[N], g[N];
static int bestx[N], cur[N];
static long long bestE;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double urand(){return (xr()>>11)*0x1.0p-53;}
static long long Ecur(){long long e=0;for(int i=0;i<N;i++)e+=(long long)xi[i]*g[i];return e;}
static void setx(int *src){
  memcpy(xi,src,N*sizeof(int));
  for(int i=0;i<N;i++){int s=0;for(int j=0;j<N;j++)s+=A[i][j]*xi[j];g[i]=s;}
}
static long long descend(){
  for(;;){
    int bp=-1;long long bd=0;
    for(int p=0;p<N;p++){long long d=-4LL*xi[p]*g[p]+Adiag[p];if(d<bd){bd=d;bp=p;}}
    if(bp<0)break;
    int xp=xi[bp];xi[bp]=-xp;int *c=Ac[bp];int t=-2*xp;
    for(int i=0;i<N;i++)g[i]+=t*c[i];
  }
  return Ecur();
}
static void writefile(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<N;i++)fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f);fclose(f);
}
static void consider(long long e){
  if(e<bestE){bestE=e;memcpy(bestx,xi,N*sizeof(int));writefile("best.txt");}
}
int main(int argc,char**argv){
  double budget=argc>1?atof(argv[1]):30.0;
  rs^=argc>2?(unsigned long long)atoll(argv[2])*2654435761ULL:12345ULL;
  for(int d=1;d<=N;d++){int nd=N/d;for(int k=1;k<=nd;k++)for(int l=k;l<=nd;l++){
      int w=nd-l+1;A[k*d-1][l*d-1]+=w;if(k!=l)A[l*d-1][k*d-1]+=w;}}
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)Ac[j][i]=A[i][j];
  for(int p=0;p<N;p++)Adiag[p]=4*A[p][p];
  // initial
  char init[1024]="x_desc.txt";
  if(argc>3)strncpy(init,argv[3],1000);
  FILE*f=fopen(init,"r");
  if(!f){fprintf(stderr,"no init\n");return 1;}
  int c,i=0;while((c=fgetc(f))!=EOF&&i<N){if(c=='+')cur[i++]=1;else if(c=='-')cur[i++]=-1;}
  fclose(f);
  setx(cur);
  bestE=descend();memcpy(bestx,xi,N*sizeof(int));writefile("best.txt");
  fprintf(stderr,"init descend %lld\n",bestE);
  clock_t t0=clock();
  long long iters=0;long long acc=0;
  int rounds=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<budget){
    rounds++;
    // start: best with random perturbation
    memcpy(cur,bestx,N*sizeof(int));
    int k=1+(int)(urand()*8);
    for(int t=0;t<k;t++){int p=(int)(urand()*N);cur[p]=-cur[p];}
    setx(cur);
    // SA phase
    double T0=(double)(200+urand()*1500), T=T0;
    int sweeps=3000;
    for(int s=0;s<sweeps;s++){
      for(int r=0;r<N;r++){
        int p=(int)(urand()*N);
        long long d=-4LL*xi[p]*g[p]+Adiag[p];
        if(d<=0||urand()<exp(-(double)d/T)){
          int xp=xi[p];xi[p]=-xp;int *cc=Ac[p];int tt=-2*xp;
          for(int q=0;q<N;q++)g[q]+=tt*cc[q];
          acc++;
        }
        iters++;
      }
      T*=0.995;
      if(T<1.0)T=1.0;
      if((s&63)==63)consider(Ecur());
      if((double)(clock()-t0)/CLOCKS_PER_SEC>budget)break;
    }
    long long e=descend();consider(e);
    if(rounds%20==0)fprintf(stderr,"round %d best %lld iters %lld\n",rounds,bestE,iters);
  }
  fprintf(stderr,"FINAL best %lld iters %lld acc %lld rounds %d\n",bestE,iters,acc,rounds);
  return 0;
}
