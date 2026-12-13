#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int C[N][N];
static int x[N], h[N];
static long long E;
static unsigned long long rs=12345;
static inline unsigned long long rnd(void){ rs ^= rs<<13; rs ^= rs>>7; rs ^= rs<<17; return rs;}
static int gcdi(int a,int b){ while(b){int t=a%b;a=b;b=t;} return a; }
static long long energy_quad(void){ long long e=0; for(int i=0;i<N;i++){ long long s=0; for(int j=0;j<N;j++) s += (long long)C[i][j]*x[j]; e += s*x[i]; } return e; }
static void recompute_h(void){ for(int i=0;i<N;i++){ long long s=0; for(int j=0;j<N;j++) if(j!=i) s += (long long)C[i][j]*x[j]; h[i]=(int)s; } }
int main(){
  for(int i=1;i<=N;i++) for(int j=1;j<=N;j++){ int g=gcdi(i,j), mx=i>j?i:j, c=0; for(int d=1;d<=g;d++) if(g%d==0) c += N/d - mx/d + 1; C[i-1][j-1]=c; }
  int mx=0; for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(C[i][j]>mx) mx=C[i][j];
  printf("maxC %d\n",mx);
  for(int i=0;i<N;i++) x[i]=(rnd()&1)?1:-1;
  E=energy_quad(); recompute_h();
  printf("start %lld\n",E);
  for(int it=0;it<200000;it++){
    int k=(int)(rnd()%N);
    long long dE=-4LL*x[k]*h[k];
    E+=dE;
    int xk=x[k];
    for(int j=0;j<N;j++) if(j!=k) h[j]-=2*C[j][k]*xk;
    h[k]=-h[k]; x[k]=-xk;
    if(it%20000==0 || it==199999){ printf("it %d E %lld quad %lld\n",it,E,energy_quad()); }
  }
  return 0;
}
