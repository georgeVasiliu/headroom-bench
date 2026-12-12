#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
#define R 14
static short W[N+1][N+1];
static int M[N+1];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rnd01(){return (double)(rnd()>>11)*(1.0/9007199254740992.0);}
static int xs[R][N+1];
static int hs[R][N+1];
static long long Es[R];
static double Ts[R];
int bx[N+1]; long long bE=1LL<<62;
static double t0;
static double now(){return (double)clock()/CLOCKS_PER_SEC;}
static long long Eof(int *xx){int t;long long e=0;for(int d=1;d<=N;d++){t=0;for(int i=d;i<=N;i+=d){t+=xx[i];e+=(long long)t*t;}}return e;}
static void computeH(int r){int *h=hs[r],*x=xs[r];for(int k=1;k<=N;k++){int s=0;for(int j=1;j<=N;j++)s+=W[k][j]*x[j];h[k]=s;}}
static void savebest(long long e,int *xx){ if(e<bE){bE=e;memcpy(bx,xx,sizeof(int)*(N+1));
  FILE*f=fopen("best.txt","w");for(int i=1;i<=N;i++)fputc(xx[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
  printf("E=%lld t=%.1f\n",e,now()-t0);fflush(stdout);} }
static void polish(int *x,int *h,long long *Ep){
  int imp=1;
  while(imp){imp=0;
    for(int k=1;k<=N;k++){int d=-4*x[k]*h[k];
      if(d<0){int xk=-x[k];x[k]=xk;*Ep+=d;for(int j=1;j<=N;j++)h[j]+=2*xk*W[k][j];imp=1;}}}
}
static double TLIM=100.0;
int main(int argc,char**argv){
  t0=now();
  if(argc>1) TLIM=atof(argv[1]);
  if(argc>2) rs^= (unsigned long long)atoll(argv[2])*0x9E3779B97F4A7C15ULL;
  for(int d=1;d<=N;d++)M[d]=N/d;
  for(int d=1;d<=N;d++){int m=M[d];for(int i=1;i<=m;i++)for(int j=1;j<=m;j++){int w=m-(i>j?i:j)+1;W[i*d][j*d]+=w;}}
  for(int k=1;k<=N;k++)W[k][k]=0;   /* drop diagonal (constant in E) */
  /* start: read best.txt if present, else alpha grid */
  int start[N+1]; int have=0;
  FILE*f=fopen("best.txt","r");
  if(f){char c;int n=0;while((c=fgetc(f))!=EOF&&n<N){if(c=='+'||c=='-'){start[++n]=c=='+'?1:-1;}}fclose(f);if(n==N)have=1;}
  if(!have){
    long long be=1LL<<62;
    for(int t=1;t<=60000;t++){double a=0.5*(double)t/60001.0;int tmp[N+1];
      for(int n=1;n<=N;n++){double v=a*n;v-=floor(v);tmp[n]=(v<0.5)?1:-1;}
      long long e=Eof(tmp); if(e<be){be=e;memcpy(start,tmp,sizeof(tmp));}}
  }
  long long se=Eof(start); savebest(se,start);
  /* temperatures */
  double Tmin=1.5,Tmax=2000.0;
  for(int r=0;r<R;r++)Ts[r]=Tmin*pow(Tmax/Tmin,(double)r/(R-1));
  for(int r=0;r<R;r++){
    if(r==0)memcpy(xs[r],bx,sizeof(int)*(N+1));
    else if(r<=2){memcpy(xs[r],bx,sizeof(int)*(N+1));int nf=20+(int)(rnd()%200);for(int i=0;i<nf;i++)xs[r][1+(int)(rnd()%N)]*=-1;}
    else for(int i=1;i<=N;i++)xs[r][i]=(rnd()&1)?1:-1;
    Es[r]=Eof(xs[r]); computeH(r); savebest(Es[r],xs[r]);
  }
  long long steps=0; int swapInt=50;
  while(now()-t0<TLIM){
    for(int r=0;r<R;r++){
      int *x=xs[r],*h=hs[r]; double T=Ts[r]; int acc=0;
      for(int rep=0;rep<40;rep++){
        int k=1+(int)(rnd()%(unsigned)N);
        int delta=-4*x[k]*h[k];
        if(delta<=0||rnd01()<exp(-(double)delta/T)){
          int xk=-x[k];x[k]=xk;Es[r]+=delta;
          short*wk=W[k];
          for(int j=1;j<=N;j++)h[j]+=2*xk*wk[j];
        }
      }
      if(Es[r]<bE)savebest(Es[r],x);
      (void)acc;
    }
    steps++;
    if(steps%swapInt==0){
      for(int r=0;r<R-1;r++){
        double b1=1.0/Ts[r],b2=1.0/Ts[r+1];
        double arg=(b1-b2)*(double)(Es[r]-Es[r+1]);
        if(arg>0||rnd01()<exp(arg)){
          static int tmp[N+1];
          memcpy(tmp,xs[r],sizeof(tmp));memcpy(xs[r],xs[r+1],sizeof(tmp));memcpy(xs[r+1],tmp,sizeof(tmp));
          memcpy(tmp,hs[r],sizeof(tmp));memcpy(hs[r],hs[r+1],sizeof(tmp));memcpy(hs[r+1],tmp,sizeof(tmp));
          long long te=Es[r];Es[r]=Es[r+1];Es[r+1]=te;
        }
      }
    }
  }
  /* polish best */
  memcpy(xs[0],bx,sizeof(int)*(N+1)); Es[0]=bE; computeH(0);
  polish(xs[0],hs[0],&Es[0]); savebest(Es[0],xs[0]);
  long long chk=Eof(bx); printf("FINAL bE=%lld scratch=%lld time=%.1f\n",bE,chk,now()-t0);
  return 0;
}
