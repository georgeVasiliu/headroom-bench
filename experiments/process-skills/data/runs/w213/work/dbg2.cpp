#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <random>
#include <chrono>
using namespace std;
static const int N=650;
static long long C[N][N]; static int x[N]; static long long h[N]; static long long E;
static inline void flipk(int k){ long long xk=x[k]; long long delta=-4LL*xk*h[k];
  for(int j=0;j<N;j++) if(j!=k) h[j]-=2LL*C[k][j]*xk; x[k]=-xk; E+=delta; }
static long long brute(){ long long s=0; for(int i=0;i<N;i++){long long t=0; for(int j=0;j<N;j++) if(j!=i) t+=C[i][j]*x[j]; s+=(long long)x[i]*t;} return s;}
int main(){
  for(int d=1;d<=N;d++){int Nd=N/d; for(int i=1;i<=Nd;i++)for(int j=1;j<=Nd;j++) C[(i-1)*d][(j-1)*d]+= Nd-max(i,j)+1;}
  mt19937_64 rng(1);
  for(int i=0;i<N;i++) x[i]=(rng()&1)?1:-1;
  for(int i=0;i<N;i++){long long s=0; for(int j=0;j<N;j++) if(j!=i) s+=C[i][j]*x[j]; h[i]=s;}
  E=0; for(int i=0;i<N;i++) E+=(long long)x[i]*h[i];
  printf("init tracked %lld brute %lld\n",E,brute());
  // descend
  int flips=0;
  while(true){ int best=-1; long long bd=0; for(int k=0;k<N;k++){long long d=-4LL*x[k]*h[k]; if(d<bd){bd=d;best=k;}} if(best<0)break; flipk(best); flips++; }
  printf("after descend flips=%d tracked %lld brute %lld\n",flips,E,brute());
  return 0;
}
