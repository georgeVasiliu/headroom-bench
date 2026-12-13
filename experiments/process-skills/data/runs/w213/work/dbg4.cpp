#include <algorithm>
#include <cstdio>
static const int N=650;
static long long C[N][N];
int main(){
  for(int d=1;d<=N;d++){int Nd=N/d; for(int i=1;i<=Nd;i++)for(int j=1;j<=Nd;j++) C[(i-1)*d][(j-1)*d]+= Nd-std::max(i,j)+1;}
  FILE*f=fopen("cmat.txt","w");
  for(int i=0;i<N;i++){for(int j=0;j<N;j++) fprintf(f,"%lld ",C[i][j]); fprintf(f,"\n");}
  fclose(f); return 0;
}
