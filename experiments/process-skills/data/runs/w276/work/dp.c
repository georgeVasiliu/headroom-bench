#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define INF 1000000000
int N=650;
int ds[8], K, R;
int *dp, *ndp;
long long SZ;
static inline long long idx(int *v){
    long long t=0;
    for(int j=0;j<K;j++) t = t*(2*R+1) + (v[j]+R);
    return t;
}
int main(int argc,char**argv){
    K = argc>1?atoi(argv[1]):2;
    R = argc>2?atoi(argv[2]):40;
    if(argc>3) N=atoi(argv[3]);
    for(int j=0;j<K;j++) ds[j]=j+1;
    SZ=1; for(int j=0;j<K;j++) SZ*= (2*R+1);
    dp=malloc(sizeof(int)*SZ); ndp=malloc(sizeof(int)*SZ);
    for(long long i=0;i<SZ;i++) dp[i]=INF;
    int v[8]; memset(v,0,sizeof(v));
    dp[idx(v)]=0;
    int *parent = malloc(sizeof(char)*SZ*N); /* choice per (step,state) : too big maybe */
    (void)parent;
    for(int i=1;i<=N;i++){
        for(long long t=0;t<SZ;t++) ndp[t]=INF;
        for(long long t=0;t<SZ;t++){
            if(dp[t]>=INF) continue;
            /* decode */
            long long q=t; for(int j=K-1;j>=0;j--){ v[j]=(int)(q%(2*R+1))-R; q/=(2*R+1); }
            for(int ch=0;ch<2;ch++){
                int xi = ch?1:-1;
                int w[8]; long long add=0; int ok=1;
                for(int j=0;j<K;j++){
                    w[j]=v[j];
                    if(i % ds[j]==0){ w[j]+=xi; if(w[j]>R||w[j]<-R){ok=0;break;} }
                }
                if(!ok) continue;
                for(int j=0;j<K;j++) if(i%ds[j]==0) add += (long long)w[j]*w[j];
                long long nt=idx(w);
                int c=dp[t]+(int)add;
                if(c<ndp[nt]) ndp[nt]=c;
            }
        }
        int *tmp=dp; dp=ndp; ndp=tmp;
    }
    int best=INF; long long bt=-1;
    for(long long t=0;t<SZ;t++) if(dp[t]<best){best=dp[t];bt=t;}
    printf("K=%d R=%d N=%d min(sum_{d<=K} F(d)) = %d\n",K,R,N,best);
    return 0;
}
