#include <stdio.h>
#include <stdint.h>
#define N 650
static int32_t Qc[N*N]; static int32_t Dg[N]; static int32_t g[N]; static int8_t x[N]; static int64_t E;
static int igcd(int a,int b){while(b){int t=a%b;a=b;b=t;}return a;}
static void buildQ(void){int i,j,d,m;static int32_t sigma[N+1],S1[N+1];
 for(i=0;i<=N;i++){sigma[i]=0;S1[i]=0;}
 for(d=1;d<=N;d++){int L=N/d;for(m=d;m<=N;m+=d){sigma[m]+=d;S1[m]+=L+1;}}
 for(i=1;i<=N;i++)for(j=1;j<=N;j++){int gg=igcd(i,j);int mx=i>j?i:j;Qc[(i-1)*N+(j-1)]=S1[gg]-(mx/gg)*sigma[gg];}
 for(i=1;i<=N;i++)Dg[i-1]=Qc[(i-1)*N+(i-1)];}
static int64_t brute(void){int64_t e=0;for(int d=1;d<=N;d++){int64_t t=0;for(int i=d;i<=N;i+=d){t+=x[i-1];e+=t*t;}}return e;}
static void init_state(void){int i,j;int64_t e=0;for(i=0;i<N;i++)g[i]=0;
 for(i=0;i<N;i++){int32_t*row=Qc+i*N;int xi=x[i];if(xi>0)for(j=0;j<N;j++)g[j]+=row[j];else for(j=0;j<N;j++)g[j]-=row[j];}
 for(i=0;i<N;i++)e+=(int64_t)x[i]*g[i];E=e;}
int main(){buildQ();for(int i=0;i<N;i++)x[i]=(i*37%3==0)?1:-1;
 init_state();printf("E=%lld brute=%lld\n",(long long)E,(long long)brute());
 for(int t=0;t<50;t++){int i=t*13%N;int64_t d=-4LL*x[i]*g[i]+4LL*Dg[i];
   int32_t*row=Qc+i*N; if(x[i]>0)for(int j=0;j<N;j++)g[j]-=2*row[j]; else for(int j=0;j<N;j++)g[j]+=2*row[j];
   x[i]=-x[i];E+=d;
   printf("%d E=%lld brute=%lld\n",t,(long long)E,(long long)brute()); if(t<3||t>47) ; }
 return 0;}
