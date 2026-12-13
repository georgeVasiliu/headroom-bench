#include <stdio.h>
#include <string.h>
#define N 650
static int A[N][N];
int main(){
    memset(A,0,sizeof(A));
    for(int d=1;d<=N;d++){int n=N/d;
        for(int i=1;i<=n;i++)for(int j=1;j<=n;j++){int mx=i>j?i:j;A[i*d-1][j*d-1]+=n-mx+1;}}
    long long tr=0; for(int k=0;k<N;k++)tr+=A[k][k];
    printf("trace=%lld A00=%d A01=%d A02=%d\n",tr,A[0][0],A[0][1],A[0][2]);
    return 0;
}
