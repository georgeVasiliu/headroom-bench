#define N 650
#include <stdio.h>
#include <stdlib.h>
static int kd[N+1], x[N+1], ndiv[N+1], divs[N+1][20];
static long long g[N+1], g2[N+1];
static void setup(void){
    for(int d=1;d<=N;d++){ kd[d]=N/d; for(int i=d;i<=N;i+=d) divs[i][ndiv[i]++]=d; }
}
static void calcg(long long*G){
    for(int i=1;i<=N;i++) G[i]=0;
    static long long Ss[N+2],T[N+2];
    for(int d=1;d<=N;d++){ int k=kd[d]; int s=0;
        for(int m=1;m<=k;m++){ s+=x[m*d]; Ss[m]=s; }
        T[k+1]=0; for(int m=k;m>=1;m--) T[m]=T[m+1]+Ss[m];
        for(int m=1;m<=k;m++) G[m*d]+=T[m];
    }
}
int main(){
    setup(); srand(1);
    for(int i=1;i<=N;i++) x[i]=(rand()&1)?1:-1;
    int i=577;
    printf("ndiv=%d divs=%d %d x=%d\n",ndiv[i],divs[i][0],divs[i][1],x[i]);
    calcg(g);
    int dl=-2*x[i];
    for(int q=0;q<ndiv[i];q++){ int d=divs[i][q], k=kd[d], mi=i/d; int c1=k-mi+1;
        printf("d=%d k=%d mi=%d c1=%d\n",d,k,mi,c1);
    }
    x[i]=-x[i]; calcg(g2);
    printf("diff at j=1: %lld, j=600: %lld, j=577: %lld, j=650: %lld\n",g2[1]-g[1],g2[600]-g[600],g2[577]-g[577],g2[650]-g[650]);
    return 0;
}
