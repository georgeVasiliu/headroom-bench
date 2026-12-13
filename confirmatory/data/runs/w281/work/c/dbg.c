#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
int K[N+1],off[N+1];
int Qarr[4400]; int *Q[N+1];
int x[N+1]; int g[N+1]; int cst[N+1];
int divs[N+1][24]; int ndiv[N+1];
long long E; int Sarr[4400]; int *S[N+1];
void build(void){
  int tot=0;
  for(int d=1;d<=N;d++){K[d]=N/d;off[d]=tot;tot+=K[d]+1;}
  for(int d=1;d<=N;d++){Q[d]=Qarr+off[d];S[d]=Sarr+off[d];}
  for(int d=1;d<=N;d++)ndiv[d]=0;
  for(int d=1;d<=N;d++)for(int j=d;j<=N;j+=d)divs[j][ndiv[j]++]=d;
  for(int j=1;j<=N;j++){int c=0;for(int q=0;q<ndiv[j];q++){int d=divs[j][q];c+=K[d]-j/d+1;}cst[j]=c;}
}
void recompute(void){
  E=0; for(int j=1;j<=N;j++)g[j]=0;
  for(int d=1;d<=N;d++){int t=0;for(int m=1;m<=K[d];m++){t+=x[m*d];S[d][m]=t;E+=(long long)t*t;}}
  for(int d=1;d<=N;d++){int s=0;for(int m=K[d];m>=1;m--){s+=S[d][m];Q[d][m]=s;}}
  for(int j=1;j<=N;j++)for(int q=0;q<ndiv[j];q++){int d=divs[j][q];g[j]+=Q[d][j/d];}
}
long long naive(void){long long e=0;for(int d=1;d<=N;d++){int t=0;for(int m=1;m<=K[d];m++){t+=x[m*d];e+=(long long)t*t;}}return e;}
int main(){
  build(); srand(5);
  for(int j=1;j<=N;j++)x[j]=(rand()&1)?1:-1;
  recompute();
  printf("E=%lld naive=%lld\n",E,naive());
  for(int t=0;t<20;t++){
    int j=1+rand()%N;
    long long dj=4LL*cst[j]-4LL*x[j]*g[j];
    int a=x[j];
    for(int q=0;q<ndiv[j];q++){
      int d=divs[j][q]; int m0=j/d; int kd=K[d];
      for(int m=1;m<=kd;m++){int cnt=kd-(m>m0?m:m0)+1;int dec=2*a*cnt;Q[d][m]-=dec;g[m*d]-=dec;}
    }
    x[j]=-a;
    long long nn=naive();
    printf("j=%d dj=%lld E+dj=%lld naive=%lld %s\n",j,dj,E+dj,nn,(E+dj==nn)?"OK":"BAD");
    E+=dj;
  }
}
