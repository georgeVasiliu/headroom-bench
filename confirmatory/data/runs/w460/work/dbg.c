#define N 650
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int kd[N+1], x[N+1], ndiv[N+1], divs[N+1][20], Aii[N+1];
static long long g[N+1];
static void setup(void){
    for(int d=1;d<=N;d++){ kd[d]=N/d; for(int i=d;i<=N;i+=d) divs[i][ndiv[i]++]=d; }
    for(int i=1;i<=N;i++){ int a=0; for(int q=0;q<ndiv[i];q++){int d=divs[i][q]; a+=kd[d]-i/d+1;} Aii[i]=a; }
}
static void calcg(void){
    for(int i=1;i<=N;i++) g[i]=0;
    static long long Ss[N+2],T[N+2];
    for(int d=1;d<=N;d++){ int k=kd[d]; int s=0;
        for(int m=1;m<=k;m++){ s+=x[m*d]; Ss[m]=s; }
        T[k+1]=0; for(int m=k;m>=1;m--) T[m]=T[m+1]+Ss[m];
        for(int m=1;m<=k;m++) g[m*d]+=T[m];
    }
}
static long long calcE(void){ long long e=0;
    for(int d=1;d<=N;d++){ int k=kd[d]; int s=0; for(int m=1;m<=k;m++){ s+=x[m*d]; e+=(long long)s*s; } }
    return e; }
static void flip(int i){
    int dl=-2*x[i]; x[i]=-x[i];
    for(int q=0;q<ndiv[i];q++){ int d=divs[i][q], k=kd[d], mi=i/d; int c1=k-mi+1;
        for(int j=d;j<=i;j+=d) g[j]+=(long long)dl*c1;
        for(int mj=mi+1;mj<=k;mj++) g[mj*d]+=(long long)dl*(k-mj+1);
    }
}
int main(){
    setup();
    srand(1);
    for(int i=1;i<=N;i++) x[i]=(rand()&1)?1:-1;
    calcg(); long long E=calcE();
    /* verify g == A x */
    long long E2=0; for(int i=1;i<=N;i++) E2+=x[i]*g[i];
    printf("E=%lld  x.g=%lld\n",E,E2);
    for(int t=0;t<20;t++){
        int i=1+rand()%N;
        long long pred=-4LL*x[i]*g[i]+4LL*Aii[i];
        flip(i);
        long long En=calcE();
        printf("i=%d pred=%lld actual=%lld\n",i,pred,En-E);
        E=En;
        long long E3=0; for(int k=1;k<=N;k++) E3+=x[k]*g[k];
        if(E3!=E) printf("   MISMATCH x.g=%lld vs E=%lld\n",E3,E);
    }
    return 0;
}
