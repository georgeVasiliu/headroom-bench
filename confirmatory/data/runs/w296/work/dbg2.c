#include <stdio.h>
#include <stdlib.h>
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
  /* symmetry check */
  int asym=0; for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(C[i][j]!=C[j][i]) asym++;
  printf("asym %d\n",asym);
  for(int i=0;i<N;i++) x[i]=(rnd()&1)?1:-1;
  E=energy_quad(); recompute_h();
  for(int it=0;it<5;it++){
    int k=(int)(rnd()%N);
    long long dE=-4LL*x[k]*h[k];
    int xk=x[k];
    E+=dE;
    for(int j=0;j<N;j++) if(j!=k) h[j]-=2*C[j][k]*xk;
    h[k]=-h[k]; x[k]=-xk;
    int hh[N]; memcpy(hh,h,sizeof h); recompute_h();
    int bad=0; for(int i=0;i<N;i++) if(hh[i]!=h[i]) bad++;
    printf("it %d k %d E %lld quad %lld hbad %d\n",it,k,E,energy_quad(),bad);
  }
  return 0;
}
