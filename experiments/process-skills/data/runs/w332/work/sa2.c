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
static long long bestE; static int bestx[650]; static char*outf;
static void savebest(void){FILE*f=fopen(outf,"w");for(int i=0;i<N;i++)fputc(bestx[i]>0?'+':'-',f);fputc('\n',f);fclose(f);}
static void fields(int*x,int*F){for(int i=0;i<N;i++){long long s=0;const int*ci=c+i*N;for(int j=0;j<N;j++)s+=ci[j]*(long long)x[j];F[i]=(int)s;}}
static long long tote(int*x,int*F){long long s=C0;for(int i=0;i<N;i++)s+=(long long)x[i]*F[i];return s;}

int main(int argc,char**argv){
  double timelimit=atof(argv[1]);
  double thi=atof(argv[2]), tlo=atof(argv[3]);
  int sweeps=atoi(argv[4]);
  unsigned long long seed=strtoull(argv[5],0,10);
  char*inf=argv[6]; outf=argv[7];
  double pertmax=argc>8?atof(argv[8]):20.0;
  rs=seed*2654435761ULL+88172645463325252ULL; if(!rs)rs=12345;
  c=malloc(sizeof(int)*(size_t)N*N); memset(c,0,sizeof(int)*(size_t)N*N);
  for(int d=1;d<=N;d++){int n=N/d;
    for(int i=d;i<=N;i+=d)for(int j=d;j<=N;j+=d){int mx=i>j?i:j;c[(i-1)*N+(j-1)]+=n-mx/d+1;}}
  for(int i=0;i<N;i++)c[i*N+i]=0;
  C0=0;for(int d=1;d<=N;d++){long long n=N/d;C0+=n*(n+1)/2;}
  int x[650],F[650];
  FILE*fi=fopen(inf,"r");
  if(fi){ int k=0,ch; while((ch=fgetc(fi))!=EOF&&k<N){ if(ch=='+')x[k++]=1; else if(ch=='-')x[k++]=-1;} fclose(fi); if(k!=N){printf("bad init\n");return 1;} }
  else { double phi=(sqrt(5.0)-1)/2; for(int i=1;i<=N;i++){double f=i*phi;f-=floor(f);x[i-1]=f<0.5?1:-1;} }
  bestE=energy(x); memcpy(bestx,x,sizeof(x)); savebest();
  printf("init E=%lld\n",bestE);fflush(stdout);
  double t0=now(); long long round=0; double logt=log(tlo/thi);
  while(now()-t0<timelimit){
    round++;
    if(round>1){ memcpy(x,bestx,sizeof(x));
      int P=1+(int)(rndd()*pertmax);
      for(int k=0;k<P;k++){int i=rnd()%N;x[i]=-x[i];}
    }
    fields(x,F); long long E=tote(x,F);
    for(int s=0;s<sweeps;s++){
      double T=thi*exp(logt*(double)s/sweeps); double invT=1.0/T;
      for(int k=0;k<N;k++){
        int i=rnd()%N;
        int dE=-4*x[i]*F[i];
        if(dE>0 && rndd()>=exp(-dE*invT)) continue;
        int xi=x[i]; const int*ci=c+i*N;
        for(int j=0;j<N;j++)F[j]-=2*xi*ci[j];
        x[i]=-xi; E+=dE;
      }
      if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));savebest();}
    }
    int improved=1;
    while(improved){improved=0;
      for(int i=0;i<N;i++){int dE=-4*x[i]*F[i];if(dE<0){int xi=x[i];const int*ci=c+i*N;for(int j=0;j<N;j++)F[j]-=2*xi*ci[j];x[i]=-xi;E+=dE;improved=1;}}
    }
    if(E<bestE){bestE=E;memcpy(bestx,x,sizeof(x));savebest();printf("  round %lld E=%lld t=%.2f\n",round,bestE,now()-t0);fflush(stdout);}
  }
  printf("FINAL %s bestE=%lld direct=%lld rounds=%lld\n",outf,bestE,energy(bestx),round);
  return 0;
}
