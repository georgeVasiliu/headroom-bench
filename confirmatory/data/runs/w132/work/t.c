#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int A[N][N],diag_[N],x[N],y[N];
static long long Ecur;
static void buildA(void){
    memset(A,0,sizeof(A));
    for(int d=1;d<=N;d++){int n=N/d;
        for(int i=1;i<=n;i++)for(int j=1;j<=n;j++){int mx=i>j?i:j;A[(i-1)*d][(j-1)*d]+=n-mx+1;}}
    for(int k=0;k<N;k++)diag_[k]=A[k][k];
}
static void init_state(void){
    for(int k=0;k<N;k++)y[k]=0;
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)y[j]+=A[j][i]*x[i];
    Ecur=0;for(int k=0;k<N;k++)Ecur+=(long long)x[k]*y[k];
}
static long long directE(void){
    long long e=0;
    for(int d=1;d<=N;d++){long long t=0;for(int i=d;i<=N;i+=d){t+=x[i-1];e+=t*t;}}
    return e;
}
int main(){
    buildA();
    srand(5);
    for(int k=0;k<N;k++)x[k]=(rand()&1)?1:-1;
    init_state();
    printf("init: Ecur=%lld direct=%lld\n",Ecur,directE());
    for(int it=0;it<1000;it++){
        int k=rand()%N;
        Ecur += -4LL*x[k]*y[k]+4LL*diag_[k];
        int s=-2*x[k];
        for(int i=0;i<N;i++)y[i]+=s*A[i][k];
        x[k]=-x[k];
        if(it%200==0)printf("it%d Ecur=%lld direct=%lld\n",it,Ecur,directE());
    }
    return 0;
}
