#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 650
static int C[N+1][N+1];
static int x[N+1], bestx[N+1];
static long long h[N+1];
static long long bestE;
static double now(){ return (double)clock()/CLOCKS_PER_SEC; }
long long computeE(){
  long long E=0;
  for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){ t+=x[i]; E+=t*t; } }
  return E;
}
void savebest(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=1;i<=N;i++) fputc(bestx[i]>0?'+':'-',f);
  fputc('\n',f); fclose(f);
}
void recompute_h(){
  for(int i=1;i<=N;i++){ long long s=0; for(int j=1;j<=N;j++) if(j!=i) s+=(long long)C[i][j]*x[j]; h[i]=s; }
}
long long descend(){
  recompute_h();
  for(;;){
    int bi=0; long long bd=0;
    for(int i=1;i<=N;i++){ long long d=-4LL*x[i]*h[i]; if(d<bd){bd=d;bi=i;} }
    if(!bi) break;
    int i=bi, old=x[i]; x[i]=-old;
    for(int j=1;j<=N;j++) if(j!=i) h[j]+= -2LL*old*C[j][i];
  }
  return computeE();
}
int main(int argc,char**argv){
  double tl = argc>1?atof(argv[1]):30.0;
  for(int d=1;d<=N;d++){ int M=N/d;
    for(int k=1;k<=M;k++) for(int l=1;l<=M;l++){ int w=M+1-(k>l?k:l); C[k*d][l*d]+=w; } }
  srand(12345);
  bestE=1LL<<60;
  long long iters=0;
  double t=now();
  int first=1;
  while(now()-t < tl){
    // random init
    for(int i=1;i<=N;i++) x[i]= (rand()&1)?1:-1;
    long long E=descend();
    // ILS
    for(int round=0; round<200; round++){
      if(E<bestE){ bestE=E; memcpy(bestx,x,sizeof(x)); savebest("/work/best.txt");
        printf("t=%.1f it=%lld bestE=%lld\n", now()-t, iters, bestE); fflush(stdout); }
      // perturb
      int k = 2 + rand()%6;
      for(int q=0;q<k;q++){ int i=1+rand()%N; x[i]=-x[i]; }
      long long E2=descend();
      if(E2<=E || (rand()%100 < 5)) E=E2; else { /* revert? we lost x */ E=E2; }
      iters++;
      if(now()-t>=tl) break;
    }
  }
  printf("FINAL bestE=%lld iters=%lld\n", bestE, iters);
  return 0;
}
