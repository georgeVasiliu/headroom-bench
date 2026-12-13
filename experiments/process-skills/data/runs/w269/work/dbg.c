#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAXN 256
static int n;
static int a[MAXN];
static int C[MAXN];      /* C[k] k=0..n-1, C[0]=n */
static int B[2*MAXN];    /* self convolution */
static int R[MAXN];
static int T[MAXN];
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

static int bruteD(int j){ /* energy change if a[j] flipped */
    a[j]=-a[j]; long long E2=0;
    for(int k=1;k<n;k++){int c=0;for(int i=0;i+k<n;i++)c+=a[i]*a[i+k];E2+=(long long)c*c;}
    a[j]=-a[j];
    return (int)(E2-E);
}

static void flipf(int f){
    int af=a[f];
    int v[MAXN];
    for(int k=1;k<n;k++){
        int t=0; if(f-k>=0)t+=a[f-k]; if(f+k<n)t+=a[f+k];
        v[k]=-2*af*t;
    }
    int Df = -4*af*T[f] + 4*(n-1) + 8*R[f];
    int newT[MAXN];
    for(int j=0;j<n;j++){
        int d=j-f; int ad=d<0?-d:d;
        int X=C[ad];
        int idx=2*f-j; if(idx>=0&&idx<n) X -= 2*af*a[idx];
        int Y=B[j+f]-2*af*a[j];
        int anew=(j==f)?-af:a[j];
        int W=-2*af*(X+Y)+4*anew;
        int t=T[j];
        if(j!=f) t -= 2*af*C[ad];
        newT[j]=t+W;
    }
    for(int j=0;j<n;j++) if(j!=f){int idx=2*j-f; if(idx>=0&&idx<n) R[j]-=2*af*a[idx];}
    for(int k=1;k<n;k++) C[k]+=v[k];
    for(int p=0;p<=2*n-2;p++){ if(p==2*f) { /* a_f^2 term unchanged */ } else {int idx=p-f; if(idx>=0&&idx<n) B[p]-=4*af*a[idx];} }
    for(int j=0;j<n;j++) T[j]=newT[j];
    a[f]=-af;
    E+=Df;
}

int main(int argc,char**argv){
    n = argc>1?atoi(argv[1]):12;
    int trials = argc>2?atoi(argv[2]):200;
    int steps = argc>3?atoi(argv[3]):200;
    for(int t=0;t<trials;t++){
        for(int i=0;i<n;i++) a[i]= rnd(2)?1:-1;
        recompute();
        for(int s=0;s<steps;s++){
            /* check D formula */
            for(int j=0;j<n;j++){
                int bd=bruteD(j);
                int fd=-4*a[j]*T[j]+4*(n-1)+8*R[j];
                if(bd!=fd){printf("DFAIL n=%d j=%d brute=%d formula=%d\n",n,j,bd,fd);return 1;}
            }
            int f=rnd(n);
            long long Eold=E;
            flipf(f);
            /* verify state */
            int sa[MAXN],sC[MAXN],sB[2*MAXN],sR[MAXN],sT[MAXN];
            memcpy(sa,a,sizeof(a));memcpy(sC,C,sizeof(C));memcpy(sB,B,sizeof(B));memcpy(sR,R,sizeof(R));memcpy(sT,T,sizeof(T));
            long long sE=E;
            recompute();
            if(sE!=E){printf("EFAIL s=%d got %lld want %lld\n",s,sE,E);return 1;}
            if(memcmp(sa,a,sizeof(a))){printf("AFAIL\n");return 1;}
            for(int k=0;k<n;k++) if(sC[k]!=C[k]){printf("CFAIL k=%d %d vs %d\n",k,sC[k],C[k]);return 1;}
            for(int p=0;p<=2*n-2;p++) if(sB[p]!=B[p]){printf("BFAIL p=%d %d vs %d\n",p,sB[p],B[p]);return 1;}
            for(int j=0;j<n;j++) if(sR[j]!=R[j]){printf("RFAIL j=%d %d vs %d\n",j,sR[j],R[j]);return 1;}
            for(int j=0;j<n;j++) if(sT[j]!=T[j]){printf("TFAIL j=%d %d vs %d\n",j,sT[j],T[j]);return 1;}
            (void)Eold;
        }
    }
    printf("ALL OK n=%d\n",n);
    return 0;
}
