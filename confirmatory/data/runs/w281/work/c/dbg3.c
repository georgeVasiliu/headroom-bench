#include <stdio.h>
#include <stdlib.h>
#define N 650
#include <string.h>
int K[N+1],off[N+1];
int Q[5200], g[N+1], cst[N+1], x[N+1];
int divs[N+1][24], ndiv[N+1];
long long E;
void build(void){
  int tot=0;
  for(int d=1;d<=N;d++){K[d]=N/d;off[d]=tot;tot+=K[d]+1;}
  for(int d=1;d<=N;d++)ndiv[d]=0;
  for(int d=1;d<=N;d++)for(int j=d;j<=N;j+=d)divs[j][ndiv[j]++]=d;
  for(int j=1;j<=N;j++){int c=0;for(int q=0;q<ndiv[j];q++){int d=divs[j][q];c+=K[d]-j/d+1;}cst[j]=c;}
}
void full(void){
  static int S[5200];
  E=0;
  for(int d=1;d<=N;d++){int t=0;for(int m=1;m<=K[d];m++){t+=x[m*d];S[off[d]+m]=t;E+=(long long)t*t;}}
  for(int d=1;d<=N;d++){int s=0;for(int m=K[d];m>=1;m--){s+=S[off[d]+m];Q[off[d]+m]=s;}}
  for(int j=1;j<=N;j++){g[j]=0;for(int q=0;q<ndiv[j];q++){int d=divs[j][q];g[j]+=Q[off[d]+j/d];}}
}
int main(){
  build(); srand(5);
  for(int j=1;j<=N;j++)x[j]=(rand()&1)?1:-1;
  full();
  int bad=0;
  for(int step=0;step<200;step++){
    int j=1+rand()%N; int a=x[j];
    long long dj=4LL*cst[j]-4LL*x[j]*g[j];
    E+=dj;
    for(int q=0;q<ndiv[j];q++){
      int d=divs[j][q], m0=j/d, kd=K[d];
      for(int m=1;m<=kd;m++){int cnt=kd-(m>m0?m:m0)+1;int dec=2*a*cnt;Q[off[d]+m]-=dec;g[m*d]-=dec;}
    }
    x[j]=-a;
    /* save */
    static int Qs[5200], gs[N+1]; for(int i=0;i<4400;i++)Qs[i]=Q[i]; for(int i=0;i<=N;i++)gs[i]=g[i];
    long long Es=E; full();
    if(Es!=E||memcmp(Qs,Q,sizeof(Q))||memcmp(gs,g,sizeof(g))){ printf("step %d j=%d Es=%lld E=%lld Qeq=%d geq=%d\n",step,j,Es,E,!memcmp(Qs,Q,sizeof(Q)),!memcmp(gs,g,sizeof(g))); if(++bad>3)break;}
  }
  printf("done bad=%d\n",bad);
}
