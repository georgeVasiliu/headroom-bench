#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <time.h>
static int N=650;
static int *c; static long long C0;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline double rndd(void){return (rnd()>>11)*(1.0/9007199254740992.0);}
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
static long long energy(int*x){ long long E=0; for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){t+=x[i-1];E+=t*t;} } return E;}
static int bestE; static int bestx[650];
static char*outf2="best.txt";
static void savebest(void){FILE*f=fopen(outf2,"w");for(int i=0;i<N;i++)fputc(bestx[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static void fields(int*x,int*F){for(int i=0;i<N;i++){long long s=0;const int*ci=c+i*N;for(int j=0;j<N;j++)s+=ci[j]*(long long)x[j];F[i]=(int)s;}}

int main(int argc,char**argv){
  double timelimit=argc>1?atof(argv[1]):10.0;
  int ten0=argc>2?atoi(argv[2]):10;
  int ten1=argc>3?atoi(argv[3]):30;
  int stall=argc>4?atoi(argv[4]):200000;
  unsigned long long seed=argc>5?strtoull(argv[5],0,10):1;
  rs=seed*2654435761ULL+88172645463325252ULL; if(!rs)rs=12345;
  c=malloc(sizeof(int)*(size_t)N*N); memset(c,0,sizeof(int)*(size_t)N*N);
  for(int d=1;d<=N;d++){int n=N/d;
    for(int i=d;i<=N;i+=d)for(int j=d;j<=N;j+=d){int mx=i>j?i:j;c[(i-1)*N+(j-1)]+=n-mx/d+1;}}
  for(int i=0;i<N;i++)c[i*N+i]=0;
  C0=0;for(int d=1;d<=N;d++){long long n=N/d;C0+=n*(n+1)/2;}
  int x[650],F[650]; int tabu[650];
  outf2=argv[7];
  {FILE*fi=fopen(argv[6],"r");int k=0,ch;while((ch=fgetc(fi))!=EOF&&k<N){if(ch=='+')x[k++]=1;else if(ch=='-')x[k++]=-1;}fclose(fi);}
  bestE=energy(x); memcpy(bestx,x,sizeof(x)); savebest();
  printf("init E=%d\n",bestE);fflush(stdout);
  fields(x,F);
  long long E=0; for(int i=0;i<N;i++)E+=(long long)x[i]*F[i]; E+=C0;
  double t0=now(); long long iter=0,lastImp=0,restarts=0;
  for(int i=0;i<N;i++)tabu[i]=0;
  while(now()-t0<timelimit){
    // find best allowed flip
    int bdE=1<<30,bi=-1,adE=1<<30,ai=-1;
    for(int i=0;i<N;i++){
      int dE=-4*x[i]*F[i];
      if(dE<adE){adE=dE;ai=i;}
      if(dE<bdE && (tabu[i]<=iter || E+dE<bestE)){bdE=dE;bi=i;}
    }
    if(bi<0){bi=ai;bdE=adE;}
    if(bi<0)break;
    int xi=x[bi]; const int*ci=c+bi*N;
    for(int j=0;j<N;j++)F[j]-=2*xi*ci[j];
    x[bi]=-xi; E+=bdE;
    tabu[bi]=iter+ten0+(int)(rndd()*(ten1-ten0+1));
    iter++;
    if(E<bestE){bestE=(int)E;memcpy(bestx,x,sizeof(x));savebest();lastImp=iter;
      if(bestE%(1<<20)<256)printf("iter %lld E=%d t=%.1f\n",iter,bestE,now()-t0);fflush(stdout);}
    if(iter-lastImp>stall){
      restarts++;
      memcpy(x,bestx,sizeof(x));
      int P=5+(int)(rndd()*40);
      for(int k=0;k<P;k++){int i=rnd()%N;x[i]=-x[i];}
      fields(x,F); E=0;for(int i=0;i<N;i++)E+=(long long)x[i]*F[i];E+=C0;
      for(int i=0;i<N;i++)tabu[i]=0;
      lastImp=iter;
    }
  }
  printf("FINAL bestE=%d direct=%lld iters=%lld restarts=%lld t=%.1f\n",bestE,energy(bestx),iter,restarts,now()-t0);
  return 0;
}
