#define N 650
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int kd[N+1], x[N+1], ndiv[N+1], divs[N+1][20], Aii[N+1];
static long long g[N+1], g2[N+1];
static void setup(void){
    for(int d=1;d<=N;d++){ kd[d]=N/d; for(int i=d;i<=N;i+=d) divs[i][ndiv[i]++]=d; }
    for(int i=1;i<=N;i++){ int a=0; for(int q=0;q<ndiv[i];q++){int d=divs[i][q]; a+=kd[d]-i/d+1;} Aii[i]=a; }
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
static void flip(int i){
    int dl=-2*x[i]; x[i]=-x[i];
    for(int q=0;q<ndiv[i];q++){ int d=divs[i][q], k=kd[d], mi=i/d; int c1=k-mi+1;
        for(int j=d;j<=i;j+=d) g[j]+=(long long)dl*c1;
        for(int mj=mi+1;mj<=k;mj++) g[mj*d]+=(long long)dl*(k-mj+1);
    }
}
int main(){
    setup(); srand(1);
    for(int i=1;i<=N;i++) x[i]=(rand()&1)?1:-1;
    calcg(g);
    for(int t=0;t<10;t++){
        int i=1+rand()%N;
        flip(i);
        calcg(g2);
        int bad=0;
        for(int j=1;j<=N;j++) if(g[j]!=g2[j]){ if(bad<5) printf("  j=%d g=%lld g2=%lld\n",j,g[j],g2[j]); bad++; }
        printf("i=%d badcount=%d\n",i,bad);
        if(bad) { for(int j=1;j<=N;j++) g[j]=g2[j]; }
    }
    return 0;
}
