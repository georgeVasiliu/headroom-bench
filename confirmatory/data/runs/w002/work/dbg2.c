#include <stdio.h>
#include <stdlib.h>
#define N 40
static int x[N+1],L[N+1],g[N+1],Q[N+1][N+1];
static int tmpS[N+1],tmpT[N+2];
static void build_g(void){
    for (int j=1;j<=N;j++) g[j]=0;
    for (int d=1; d<=N; d++){
        int Ld = L[d], s=0;
        for (int a=1;a<=Ld;a++){ s += x[a*d]; tmpS[a]=s; }
        int t=0; tmpT[Ld+1]=0;
        for (int a=Ld;a>=1;a--){ t += (Ld-a+1)*x[a*d]; tmpT[a]=t; }
        for (int a=1;a<=Ld;a++) g[a*d] += (Ld-a+1)*tmpS[a] + tmpT[a+1];
    }
}
int main(){
    for(int d=1;d<=N;d++) L[d]=N/d;
    srand(7); for(int i=1;i<=N;i++) x[i]=rand()%2?1:-1;
    for(int i=1;i<=N;i++)for(int j=1;j<=N;j++){
        int s=0;
        for(int d=1;d<=N;d++){ if(i%d==0&&j%d==0){ int a=i/d,b=j/d; int m=a>b?a:b; s+=L[d]-m+1; } }
        Q[i][j]=s;
    }
    build_g();
    for(int j=1;j<=N;j++){
        long long v=0; for(int i=1;i<=N;i++) v+=Q[i][j]*x[i];
        if(v!=g[j]){printf("g mismatch j=%d g=%d Qx=%lld\n",j,g[j],v);}
    }
    printf("g check done\n");
    // now delta check
    for(int i=1;i<=N;i++){
        long long d=-4LL*x[i]*g[i];
        long long e0=0,e1=0;
        for(int a=1;a<=N;a++)for(int b=1;b<=N;b++) e0+=Q[a][b]*x[a]*x[b];
        x[i]=-x[i];
        for(int a=1;a<=N;a++)for(int b=1;b<=N;b++) e1+=Q[a][b]*x[a]*x[b];
        x[i]=-x[i];
        if(e1-e0!=d) printf("delta mismatch i=%d pred=%lld actual=%lld\n",i,d,e1-e0);
    }
    printf("delta check done\n");
    return 0;
}
