#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXN 256
static int n,a[MAXN],C[MAXN],B[2*MAXN],R[MAXN],T[MAXN];
static long long E;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(void){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int m){return (int)(xr()%(unsigned)m);}
static void recompute(void){
    E=0;
    for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];C[k]=c;E+=(long long)c*c;}
    C[0]=n;
    for(int p=0;p<=2*n-2;p++){int s=0;for(int u=0;u<n;u++){int v=p-u;if(v>=0&&v<n)s+=a[u]*a[v];}B[p]=s;}
    for(int j=0;j<n;j++){int s=0;for(int k=1;k<n;k++){if(j-k>=0&&j+k<n)s+=a[j-k]*a[j+k];}R[j]=s;}
    for(int j=0;j<n;j++){int s=0;for(int i=0;i<n;i++)if(i!=j){int d=i-j;if(d<0)d=-d;s+=C[d]*a[i];}T[j]=s;}
}
int main(int argc,char**argv){
    n=8;
    for(int i=0;i<n;i++)a[i]=rnd(2)?1:-1;
    recompute();
    printf("a:"); for(int i=0;i<n;i++)printf(" %d",a[i]); printf("\n");
    printf("C:"); for(int k=0;k<n;k++)printf(" %d",C[k]); printf("\n");
    printf("B:"); for(int p=0;p<=2*n-2;p++)printf(" %d",B[p]); printf("\n");
    printf("R:"); for(int j=0;j<n;j++)printf(" %d",R[j]); printf("\n");
    printf("T:"); for(int j=0;j<n;j++)printf(" %d",T[j]); printf("\n");
    int f=6, af=a[f];
    /* brute new T */
    int bT[MAXN];
    a[f]=-af;
    { int C2[MAXN]; C2[0]=n;
      for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];C2[k]=c;}
      for(int j=0;j<n;j++){int s=0;for(int i=0;i<n;i++)if(i!=j){int d=i-j;if(d<0)d=-d;s+=C2[d]*a[i];}bT[j]=s;}
      printf("brute C2:"); for(int k=0;k<n;k++)printf(" %d",C2[k]); printf("\n");
    }
    a[f]=-af;
    printf("brute T2:"); for(int j=0;j<n;j++)printf(" %d",bT[j]); printf("\n");
    /* formula */
    for(int j=0;j<n;j++){
        int d=j-f; int ad=d<0?-d:d;
        int X=C[ad]; int idx=2*f-j; if(idx>=0&&idx<n) X-=2*af*a[idx];
        int Y=B[j+f]-2*af*a[j];
        int anew=(j==f)?-af:a[j];
        int W=-2*af*(X+Y)+4*anew;
        int t=T[j]; if(j!=f) t-=2*af*C[ad];
        printf("j=%d X=%d Y=%d W=%d t=%d -> %d (brute %d)\n",j,X,Y,W,t,t+W,bT[j]);
    }
    return 0;
}
