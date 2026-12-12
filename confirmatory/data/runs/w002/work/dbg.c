#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 650
static int x[N+1],L[N+1],ndiv[N+1],divd[N+1][32],g[N+1];
static long long E;
static int tmpS[N+1],tmpT[N+2];
static void init_tables(void){
    for (int d=1; d<=N; d++) L[d] = N/d;
    for (int i=1;i<=N;i++) ndiv[i]=0;
    for (int d=1; d<=N; d++) for (int i=d; i<=N; i+=d) divd[i][ndiv[i]++]=d;
}
static void build_g(void){
    for (int j=1;j<=N;j++) g[j]=0;
    for (int d=1; d<=N; d++){
        int Ld = L[d], s=0;
        for (int a=1;a<=Ld;a++){ s += x[a*d]; tmpS[a]=s; }
        int t=0; tmpT[Ld+1]=0;
        for (int a=Ld;a>=1;a--){ t += (Ld-a+1)*x[a*d]; tmpT[a]=t; }
        for (int a=1;a<=Ld;a++) g[a*d] += (Ld-a+1)*tmpS[a] + tmpT[a+1];
    }
    long long e=0; for (int j=1;j<=N;j++) e += (long long)x[j]*g[j];
    E=e;
}
static long long direct(void){
    long long e=0;
    for(int d=1;d<=N;d++){int t=0;for(int i=d;i<=N;i+=d){t+=x[i];e+=(long long)t*t;}}
    return e;
}
static void do_flip(int i){
    int xi=x[i];
    for(int q=0;q<ndiv[i];q++){
        int d=divd[i][q], a=i/d, Ld=L[d];
        int c1=-2*xi*(Ld-a+1);
        for(int b=1;b<=a;b++) g[d*b]+=c1;
        for(int b=a+1;b<=Ld;b++) g[d*b]+=-2*xi*(Ld-b+1);
    }
    x[i]=-xi;
}
int main(){
    init_tables();
    srand(5);
    for(int i=1;i<=N;i++) x[i]=rand()%2?1:-1;
    build_g();
    printf("build_g E=%lld direct=%lld\n",E,direct());
    for(int step=0;step<2000;step++){
        int i=1+rand()%N;
        long long d_old = -4LL*x[i]*g[i];
        long long e0=E;
        E+=d_old; do_flip(i);
        long long dd=direct();
        if(dd!=E){printf("MISMATCH step %d: E=%lld direct=%lld\n",step,E,dd);return 1;}
    }
    printf("all ok E=%lld\n",E);
    return 0;
}
