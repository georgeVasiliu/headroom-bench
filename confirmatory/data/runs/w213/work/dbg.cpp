#include <cstdio>
#include <cstdlib>
#include <random>
#include <cstring>
using namespace std;
static const int N=650;
static long long C[N][N];
static int x[N]; static long long h[N]; static long long E;
static void flipk(int k){ long long xk=x[k]; long long delta=-4LL*xk*h[k];
  for(int j=0;j<N;j++) if(j!=k) h[j]-=2LL*C[k][j]*xk; x[k]=-xk; E+=delta; }
int main(){
  for(int d=1;d<=N;d++){int Nd=N/d; for(int i=1;i<=Nd;i++)for(int j=1;j<=Nd;j++) C[(i-1)*d][(j-1)*d]+= Nd-max(i,j)+1;}
  mt19937 rng(7);
  for(int i=0;i<N;i++) x[i]=(rng()&1)?1:-1;
  for(int i=0;i<N;i++){long long s=0; for(int j=0;j<N;j++) if(j!=i) s+=C[i][j]*x[j]; h[i]=s;}
  E=0; for(int i=0;i<N;i++) E+=(long long)x[i]*h[i];
  for(int t=0;t<2000;t++) flipk(rng()%N);
  long long brute=0; for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(i!=j) brute+=(long long)C[i][j]*x[i]*x[j];
  printf("tracked %lld brute %lld\n",E,brute);
  long long hb=0; for(int i=0;i<N;i++){long long s=0; for(int j=0;j<N;j++) if(j!=i) s+=C[i][j]*x[j]; if(s!=h[i]) {printf("h mismatch at %d: %lld vs %lld\n",i,s,h[i]); hb++; if(hb>5) break;}}
  return 0;
}
