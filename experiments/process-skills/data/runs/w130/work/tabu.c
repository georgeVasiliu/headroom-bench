#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define N 650
static int W[N][N];
static int Wd[N];
static uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndint(int n){return (int)(rnd()%(uint64_t)n);}
static int x[N],g[N],tabu[N],bestx[N];
static long long E,bestE;
static void savebest(const char*p){
  FILE*f=fopen(p,"w");
  for(int i=0;i<N;i++) fputc(x[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
int main(int argc,char**argv){
  int nrestart=atoi(argv[1]); int steps=atoi(argv[2]);
  int tmin=atoi(argv[3]), tmax=atoi(argv[4]); int kick=atoi(argv[5]);
  long long seed=atoll(argv[6]); rs^=seed*0x9E3779B97F4A7C15ULL;
  for(int d=1;d<=N;d++){
    int n=N/d;
    for(int k=1;k<=n;k++) for(int l=1;l<=n;l++){
      int w=n-((k>l)?k:l)+1;
      W[k*d-1][l*d-1]+=w;
    }
  }
  for(int i=0;i<N;i++) Wd[i]=W[i][i];
  bestE=1LL<<60;
  for(int r=0;r<nrestart;r++){
    if(bestE==(1LL<<60) || (r%3)==0){
      for(int i=0;i<N;i++) x[i]=(rnd()&1)?1:-1;
    } else {
      memcpy(x,bestx,sizeof(x));
      for(int k=0;k<kick;k++){int i=rndint(N); x[i]=-x[i];}
    }
    for(int i=0;i<N;i++){int s=0; for(int j=0;j<N;j++) s+=W[i][j]*x[j]; g[i]=s;}
    E=0; for(int i=0;i<N;i++) E+=(long long)x[i]*g[i];
    for(int i=0;i<N;i++) tabu[i]=0;
    for(int it=1;it<=steps;it++){
      int bi=-1; long long bd=1LL<<60;
      for(int i=0;i<N;i++){
        long long delta=-4LL*x[i]*(g[i]-Wd[i]*x[i]);
        if(tabu[i]>it && E+delta>=bestE) continue;
        if(delta<bd){bd=delta;bi=i;}
      }
      if(bi<0) break;
      int xi=x[bi]; x[bi]=-xi; E+=bd;
      for(int j=0;j<N;j++) g[j]-=2*xi*W[j][bi];
      tabu[bi]=it+tmin+rndint(tmax-tmin+1);
      if(E<bestE){bestE=E; memcpy(bestx,x,sizeof(x)); savebest("bestc.txt");
        printf("r%d it%d E=%lld\n",r,it,E); fflush(stdout);}
    }
  }
  printf("FINAL %lld\n",bestE);
  return 0;
}
