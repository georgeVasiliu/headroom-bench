#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 650
#define P 8
static int W[N][N], Wd[N];
static uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndint(int n){return (int)(rnd()%(uint64_t)n);}
static int x[N],g[N],tabu[N];
static int pool[P][N]; static long long poolE[P];
static long long E,bestE;
static void savebest(){
  char fn[64]; sprintf(fn,"sol_E%lld.txt",bestE);
  FILE*f=fopen(fn,"w"); for(int i=0;i<N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f);
}
static void evalx(){ for(int i=0;i<N;i++){int s=0; for(int j=0;j<N;j++) s+=W[i][j]*x[j]; g[i]=s;} E=0; for(int i=0;i<N;i++) E+=(long long)x[i]*g[i]; }
int main(int argc,char**argv){
  int steps=atoi(argv[1]), tmin=atoi(argv[2]), tmax=atoi(argv[3]), kickmax=atoi(argv[4]);
  long long seed=atoll(argv[5]); double tlim=atof(argv[6]);
  rs^=seed*0x9E3779B97F4A7C15ULL;
  for(int d=1;d<=N;d++){int n=N/d; for(int k=1;k<=n;k++) for(int l=1;l<=n;l++){int w=n-((k>l)?k:l)+1; W[k*d-1][l*d-1]+=w;}}
  for(int i=0;i<N;i++) Wd[i]=W[i][i];
  bestE=1LL<<60; for(int p=0;p<P;p++) poolE[p]=1LL<<60;
  clock_t t0=clock(); int r=0;
  while(1){
    if(((double)(clock()-t0))/CLOCKS_PER_SEC>tlim) break;
    r++;
    if(poolE[0]==(1LL<<60) || rndint(4)==0){
      for(int i=0;i<N;i++) x[i]=(rnd()&1)?1:-1;
    } else {
      int p=rndint(P); while(poolE[p]==(1LL<<60)) p=rndint(P);
      memcpy(x,pool[p],sizeof(x));
      int k=3+rndint(kickmax);
      for(int t=0;t<k;t++){int i=rndint(N); x[i]=-x[i];}
    }
    evalx(); for(int i=0;i<N;i++) tabu[i]=0;
    long long locE=E, bestloc=E; static int locx[N]; memcpy(locx,x,sizeof(x));
    int sinceImp=0;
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
      if(E<bestloc){bestloc=E; memcpy(locx,x,sizeof(x)); sinceImp=0;
        if(E<bestE){bestE=E; savebest(); printf("r%d it%d E=%lld t=%.1f\n",r,it,E,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout);}
      } else sinceImp++;
      if(sinceImp>steps) break;
    }
    // insert into pool if good
    int worst=0; for(int p=1;p<P;p++) if(poolE[p]>poolE[worst]) worst=p;
    if(bestloc<poolE[worst]){poolE[worst]=bestloc; memcpy(pool[worst],locx,sizeof(locx));}
  }
  printf("FINAL %lld restarts %d\n",bestE,r);
  return 0;
}
