#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 650
static short W[N+1][N+1];
static int M[N+1];
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
int x[N+1],h[N+1],bx[N+1];
long long E,bE=1LL<<62;
static double t0; static double now(){return (double)clock()/CLOCKS_PER_SEC;}
static long long Eof(int *xx){int t;long long e=0;for(int d=1;d<=N;d++){t=0;for(int i=d;i<=N;i+=d){t+=xx[i];e+=(long long)t*t;}}return e;}
static void computeH(){for(int k=1;k<=N;k++){int s=0;for(int j=1;j<=N;j++)s+=W[k][j]*x[j];h[k]=s;}}
static void savebest(){ if(E<bE){bE=E;memcpy(bx,x,sizeof(x));
  FILE*f=fopen("best.txt","w");for(int i=1;i<=N;i++)fputc(x[i]>0?'+':'-',f);fputc('\n',f);fclose(f);
  printf("E=%lld t=%.1f\n",E,now()-t0);fflush(stdout);} }
static void polish(){int imp=1;while(imp){imp=0;for(int k=1;k<=N;k++){int d=-4*x[k]*h[k];if(d<0){int xk=-x[k];x[k]=xk;E+=d;for(int j=1;j<=N;j++)h[j]+=2*xk*W[k][j];imp=1;}}}}
static double TLIM=60.0; static int TMIN=10,TMAX=25;
int main(int argc,char**argv){
  t0=now();
  if(argc>1)TLIM=atof(argv[1]);
  if(argc>2)rs^=(unsigned long long)atoll(argv[2])*0x9E3779B97F4A7C15ULL;
  if(argc>3)TMIN=atoi(argv[3]);
  if(argc>4)TMAX=atoi(argv[4]);
  for(int d=1;d<=N;d++)M[d]=N/d;
  for(int d=1;d<=N;d++){int m=M[d];for(int i=1;i<=m;i++)for(int j=1;j<=m;j++){int w=m-(i>j?i:j)+1;W[i*d][j*d]+=w;}}
  for(int k=1;k<=N;k++)W[k][k]=0;
  int n=0; FILE*f=fopen("best.txt","r");
  if(f){char c;while((c=fgetc(f))!=EOF&&n<N){if(c=='+'||c=='-'){x[++n]=c=='+'?1:-1;}}fclose(f);}
  if(n<N){for(int i=1;i<=N;i++)x[i]=(rnd()&1)?1:-1;}
  E=Eof(x); computeH(); savebest();
  long long iter=0, lastimp=0;
  int tabu[N+1]; for(int k=0;k<=N;k++)tabu[k]=0;
  while(now()-t0<TLIM){
    for(int inner=0;inner<2000;inner++){
      iter++;
      int bk=0,bd=1<<30;
      for(int k=1;k<=N;k++){
        int d=-4*x[k]*h[k];
        if(d<bd && (tabu[k]<=iter || E+d<bE)){bd=d;bk=k;}
      }
      if(bk==0){continue;}
      int kk=bk; int xk=-x[kk];x[kk]=xk;E+=bd;
      short*wk=W[kk]; for(int j=1;j<=N;j++)h[j]+=2*xk*wk[j];
      tabu[bk]=iter+TMIN+(int)(rnd()%(unsigned)(TMAX-TMIN+1));
      if(E<bE){savebest();lastimp=iter;}
    }
    if(iter-lastimp>200000){ /* diversify: restart from best with kick */
      memcpy(x,bx,sizeof(x));
      int nf=20+(int)(rnd()%100); for(int i=0;i<nf;i++)x[1+(int)(rnd()%N)]*=-1;
      E=Eof(x);computeH();
      for(int k=0;k<=N;k++)tabu[k]=iter;
      lastimp=iter;
    }
  }
  memcpy(x,bx,sizeof(x));E=bE;computeH();polish();savebest();
  printf("FINAL bE=%lld scratch=%lld time=%.1f\n",bE,Eof(bx),now()-t0);
  return 0;
}
