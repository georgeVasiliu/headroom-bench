#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define N 650
static int C[N+1][N+1];
static int x[N+1], best[N+1];
static long long h[N+1];
static long long bestE;
static double t0;
static double now(){ return (double)clock()/CLOCKS_PER_SEC; }

long long computeE(){
  long long E=0;
  for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){ t+=x[i]; E+=t*t; } }
  return E;
}
void savebest(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=1;i<=N;i++) fputc(best[i]>0?'+':'-',f);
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
int main(){
  // build C
  for(int d=1;d<=N;d++){
    int M=N/d;
    for(int k=1;k<=M;k++) for(int l=1;l<=M;l++){
      int w = M+1-(k>l?k:l);
      C[k*d][l*d]+=w;
    }
  }
  // lower bound
  long long lb=0; for(int d=1;d<=N;d++){ int M=N/d; lb += (M+1)/2; }
  printf("parity lower bound ~ %lld\n", lb);
  // candidates
  // 1 alternating
  for(int i=1;i<=N;i++) x[i]= (i%2)?1:-1;
  printf("alternating E=%lld\n", computeE());
  // 2 all +1
  for(int i=1;i<=N;i++) x[i]=1;
  printf("allplus E=%lld\n", computeE());
  // 3 random avg over 20
  srand(1); double sum=0;
  for(int r=0;r<20;r++){ for(int i=1;i<=N;i++) x[i]= rand()&1?1:-1; sum+=computeE(); }
  printf("random avg E=%.1f\n", sum/20);
  // 4 period 4 variants
  for(int p=1;p<16;p++){
    for(int i=1;i<=N;i++){ int v=(i-1)%4; x[i] = ( (p>>v)&1 )?1:-1; }
    printf("per4 pat%2d E=%lld\n", p, computeE());
  }
  // 5 Thue-Morse variants
  for(int sh=0;sh<2;sh++){
    for(int i=1;i<=N;i++){ int v=__builtin_popcount(i+sh); x[i]= v&1?-1:1; }
    printf("TM shift%d E=%lld\n", sh, computeE());
  }
  // Rudin-Shapiro
  { for(int i=0;i<N;i++){ unsigned k=i; unsigned p=0; for(int b=0;b<12;b++){ p ^= ((k>>b)&1)&((k>>(b+1))&1); } x[i+1]= p&1?-1:1; }
    printf("RS E=%lld\n", computeE()); }
  return 0;
}
