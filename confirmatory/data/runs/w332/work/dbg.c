#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int N=650; static int *c; static long long C0;
static int x[650],F[650];
static void fields(void){for(int i=0;i<N;i++){long long s=0;const int*ci=c+i*N;for(int j=0;j<N;j++)s+=ci[j]*(long long)x[j];F[i]=(int)s;}}
static long long energy(void){ long long E=0; for(int d=1;d<=N;d++){ long long t=0; for(int i=d;i<=N;i+=d){t+=x[i-1];E+=t*t;} } return E;}
int main(){
  c=malloc(sizeof(int)*(size_t)N*N); memset(c,0,sizeof(int)*(size_t)N*N);
  for(int d=1;d<=N;d++){int n=N/d;for(int i=d;i<=N;i+=d)for(int j=d;j<=N;j+=d){int mx=i>j?i:j;c[(i-1)*N+(j-1)]+=n-mx/d+1;}}
  for(int i=0;i<N;i++)c[i*N+i]=0;
  C0=0;for(int d=1;d<=N;d++){long long n=N/d;C0+=n*(n+1)/2;}
  FILE*fi=fopen("out_B.txt","r"); int k=0,ch; while((ch=fgetc(fi))!=EOF&&k<N){if(ch=='+')x[k++]=1;else if(ch=='-')x[k++]=-1;} fclose(fi);
  fields(); long long E=C0; for(int i=0;i<N;i++)E+=(long long)x[i]*F[i];
  printf("E=%lld direct=%lld\n",E,energy());
  int K=4; int S[4]={2,5,100,101};
  int z[4],g[4],zb[4]; int cc[16];
  for(int t=0;t<K;t++) z[t]=x[S[t]];
  for(int t=0;t<K;t++) g[t]=F[S[t]];
  for(int t=0;t<K;t++)for(int u=0;u<K;u++) cc[t*K+u]=c[S[t]*N+S[u]];
  long long Erel=0,bErel=0; int found=0;
  for(long long st=1;st<(1LL<<K);st++){int b=__builtin_ctzll(st);int dE=-4*z[b]*g[b];int zb2=z[b];
    for(int u=0;u<K;u++) if(u!=b) g[u]-=2*zb2*cc[b*K+u];
    z[b]=-zb2; Erel+=dE; if(Erel<bErel){bErel=Erel;memcpy(zb,z,sizeof(int)*K);found=1;}}
  printf("found=%d bErel=%lld Erel=%lld\n",found,bErel,Erel);
  // verify: apply best and compare energies
  int y[650]; memcpy(y,x,sizeof(x));
  for(int t=0;t<K;t++) if(zb[t]!=x[S[t]]) x[S[t]]=-x[S[t]];
  printf("after apply: direct=%lld expected=%lld\n",energy(),E+bErel);
  return 0;
}
