#include <algorithm>
#include <cstdio>
#include <cstdlib>
using namespace std;
static const int N=650;
static long long C[N][N]; static int x[N];
int main(int argc,char**argv){
  for(int d=1;d<=N;d++){int Nd=N/d; for(int i=1;i<=Nd;i++)for(int j=1;j<=Nd;j++) C[(i-1)*d][(j-1)*d]+= Nd-max(i,j)+1;}
  FILE*f=fopen(argv[1],"r"); char buf[10000]; int n=0;
  while(fgets(buf,sizeof buf,f)){ for(char*p=buf;*p;p++){ if(*p=='+')x[n++]=1; else if(*p=='-')x[n++]=-1; } }
  fclose(f); printf("n=%d\n",n);
  long long s=0; for(int i=0;i<N;i++){long long t=0; for(int j=0;j<N;j++) if(j!=i) t+=C[i][j]*x[j]; s+=(long long)x[i]*t;}
  printf("mine %lld\n",s);
  long long diag=0; for(int i=0;i<N;i++) diag+=C[i][i];
  printf("diag %lld true %lld\n",diag,diag+s);
  return 0;
}
