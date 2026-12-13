#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXN 64
static int n=5,a[MAXN],C[MAXN],B[2*MAXN],R[MAXN],T[MAXN];
static long long E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int m){return (int)(xr()%(unsigned)m);}
static long long es(void){long long e=0;for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];e+=(long long)c*c;}return e;}
static void recompute(void){
    E=es();
    for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];C[k]=c;}
    C[0]=n;
    for(int p=0;p<=2*n-2;p++){int s=0;for(int u=0;u<n;u++){int v=p-u;if(v>=0&&v<n)s+=a[u]*a[v];}B[p]=s;}
    for(int j=0;j<n;j++){int s=0;for(int k=1;k<n;k++){if(j-k>=0&&j+k<n)s+=a[j-k]*a[j+k];}R[j]=s;}
    for(int j=0;j<n;j++){int s=0;for(int i=0;i<n;i++)if(i!=j){int d=i-j;if(d<0)d=-d;s+=C[d]*a[i];}T[j]=s;}
}
static inline int Di(int i){return -4*a[i]*T[i]+4*(n-1)+8*R[i];}
int main(){
    for(int tr=0;tr<300;tr++){
        for(int i=0;i<n;i++)a[i]=rnd(2)?1:-1;
        recompute();
        for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
            int d=i-j;if(d<0)d=-d;
            int t1=2*i-j, t2=2*j-i;
            long long pred=(long long)Di(i)+Di(j)+16LL*a[i]*a[j]*C[d]+8LL*a[i]*a[j]*B[i+j]-32;
            if(t1>=0&&t1<n) pred -= 16LL*a[j]*a[t1];
            if(t2>=0&&t2<n) pred -= 16LL*a[i]*a[t2];
            a[i]=-a[i];a[j]=-a[j];long long act=es()-E;a[i]=-a[i];a[j]=-a[j];
            if(pred!=act){printf("FAIL i=%d j=%d pred=%lld act=%lld\n",i,j,pred,act);return 1;}
        }
    }
    printf("PAIR OK\n");return 0;
}
