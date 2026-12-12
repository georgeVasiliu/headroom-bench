#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 650
#define P 10
#define T 40
static int W[N][N], Wd[N];
static uint64_t rs=88172645463325252ULL;
static inline uint64_t rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndint(int n){return (int)(rnd()%(uint64_t)n);}
static int x[N],g[N];
static int pool[P][N]; static long long poolE[P];
static long long E,bestE;
static void evalx(){ for(int i=0;i<N;i++){int s=0; for(int j=0;j<N;j++) s+=W[i][j]*x[j]; g[i]=s;} E=0; for(int i=0;i<N;i++) E+=(long long)x[i]*g[i]; }
static inline void flip(int i){int xi=x[i]; x[i]=-xi; for(int j=0;j<N;j++) g[j]-=2*xi*W[j][i]; }
static void savebest(){ char fn[64]; sprintf(fn,"ils_E%lld.txt",bestE);
  FILE*f=fopen(fn,"w"); for(int i=0;i<N;i++) fputc(x[i]>0?'+':'-',f); fputc('\n',f); fclose(f); }
int main(int argc,char**argv){
  int kickmax=atoi(argv[1]); long long seed=atoll(argv[2]); double tlim=atof(argv[3]);
  rs^=seed*0x9E3779B97F4A7C15ULL;
  for(int d=1;d<=N;d++){int n=N/d; for(int k=1;k<=n;k++) for(int l=1;l<=n;l++){int w=n-((k>l)?k:l)+1; W[k*d-1][l*d-1]+=w;}}
  for(int i=0;i<N;i++) Wd[i]=W[i][i];
  bestE=1LL<<60; for(int p=0;p<P;p++) poolE[p]=1LL<<60;
  clock_t t0=clock(); int r=0; long long ntr=0;
  while(((double)(clock()-t0))/CLOCKS_PER_SEC<tlim){
    r++;
    if(poolE[0]==(1LL<<60) || rndint(5)==0){ for(int i=0;i<N;i++) x[i]=(rnd()&1)?1:-1; }
    else { int p=rndint(P); while(poolE[p]==(1LL<<60)) p=rndint(P); memcpy(x,pool[p],sizeof(x));
      int k = (rndint(3)==0)? 2+rndint(kickmax*6) : 2+rndint(kickmax);
      for(int t=0;t<k;t++){int i=rndint(N); x[i]=-x[i];} }
    evalx();
    while(1){
      while(1){
        int bi=-1; long long bd=0;
        for(int i=0;i<N;i++){ long long delta=-4LL*x[i]*(g[i]-Wd[i]*x[i]); if(delta<bd){bd=delta;bi=i;} }
        if(bi<0) break;
        E+=bd; flip(bi);
      }
      int pi=-1,pj=-1; long long pbd=0;
      for(int i=0;i<N;i++){
        long long Ai=-4LL*x[i]*(g[i]-Wd[i]*x[i]); const int*Wi=W[i];
        for(int j=i+1;j<N;j++){
          if(x[i]==x[j]) continue;
          long long d=Ai-4LL*x[j]*(g[j]-Wd[j]*x[j])-8LL*Wi[j];
          if(d<pbd){pbd=d;pi=i;pj=j;}
        }
      }
      if(pi>=0){ E+=pbd; flip(pi); flip(pj); continue; }
      // triple scan
      long long tv[T]; int ti[T],tj[T]; int cnt=0;
      for(int i=0;i<N;i++){
        long long Ai=-4LL*x[i]*(g[i]-Wd[i]*x[i]); const int*Wi=W[i];
        for(int j=i+1;j<N;j++){
          if(x[i]==x[j]) continue;
          long long d=Ai-4LL*x[j]*(g[j]-Wd[j]*x[j])-8LL*Wi[j];
          if(cnt<T || d<tv[cnt-1]){
            int q = (cnt<T)?cnt++:T-1;
            while(q>0 && tv[q-1]>d){ tv[q]=tv[q-1]; ti[q]=ti[q-1]; tj[q]=tj[q-1]; q--; }
            tv[q]=d; ti[q]=i; tj[q]=j;
          }
        }
      }
      long long best3=0; int bi=-1,bj=-1,bk=-1;
      for(int t=0;t<cnt;t++){
        int i=ti[t], j=tj[t]; long long p=tv[t];
        for(int k=0;k<N;k++){
          if(k==i||k==j) continue;
          long long d=p-4LL*x[k]*(g[k]-Wd[k]*x[k])+8LL*x[k]*(x[i]*W[i][k]+x[j]*W[j][k]);
          if(d<best3){best3=d;bi=i;bj=j;bk=k;}
        }
      }
      if(bi<0) break;
      ntr++; E+=best3; flip(bi); flip(bj); flip(bk);
    }
    if(E<bestE){bestE=E; savebest(); printf("r%d E=%lld t=%.1f\n",r,E,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout);}
    int worst=0; for(int p=1;p<P;p++) if(poolE[p]>poolE[worst]) worst=p;
    if(E<poolE[worst]){poolE[worst]=E; memcpy(pool[worst],x,sizeof(x));}
  }
  printf("FINAL %lld r%d triples%lld\n",bestE,r,ntr);
  return 0;
}
