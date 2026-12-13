#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <algorithm>
using namespace std;
static const int N=650;
static int C[N][N]; static int x[N]; static int h[N]; static long long E;
static void recompute(){ for(int i=0;i<N;i++){int s=0;const int*row=C[i]; for(int j=0;j<N;j++) if(j!=i) s+=row[j]*x[j]; h[i]=s;} E=0; for(int i=0;i<N;i++) E+=(long long)x[i]*h[i]; }
static inline void flipk(int k){ int xk=x[k]; E-=4LL*(long long)xk*h[k]; const int*row=C[k]; for(int j=0;j<N;j++) if(j!=k) h[j]-=2*row[j]*xk; x[k]=-xk; }
static void descend(){ while(true){ int b=-1; long long bd=0; for(int k=0;k<N;k++){ long long d=-4LL*(long long)x[k]*h[k]; if(d<bd){bd=d;b=k;} } if(b<0)return; flipk(b);} }
int main(int argc,char**argv){
  for(int d=1;d<=N;d++){int Nd=N/d; for(int i=1;i<=Nd;i++)for(int j=1;j<=Nd;j++) C[i*d-1][j*d-1]+= Nd-max(i,j)+1;}
  FILE*f=fopen(argv[1],"r"); int n=0,ch; while((ch=fgetc(f))!=EOF){ if(ch=='+')x[n++]=1; else if(ch=='-')x[n++]=-1;} fclose(f);
  recompute(); descend(); printf("start E=%lld (true %lld)\n",E,E+347929);
  int rounds=0;
  while(true){
    // best improving 2-flip
    long long bd=0; int bi=-1,bj=-1;
    for(int i=0;i<N;i++){ long long xi=x[i], hi=h[i];
      for(int j=i+1;j<N;j++){
        long long d=-4LL*(xi*hi + (long long)x[j]*h[j]) + 8LL*C[i][j]*xi*x[j];
        if(d<bd){bd=d;bi=i;bj=j;}
      } }
    if(bi<0) break;
    flipk(bi); flipk(bj); descend(); rounds++;
    printf("2flip round %d -> E=%lld\n",rounds,E);
  }
  printf("final E=%lld true=%lld\n",E,E+347929);
  FILE*g=fopen("p1.txt","w"); for(int i=0;i<N;i++) fputc(x[i]>0?'+':'-',g); fputc('\n',g); fclose(g);
  return 0;
}
