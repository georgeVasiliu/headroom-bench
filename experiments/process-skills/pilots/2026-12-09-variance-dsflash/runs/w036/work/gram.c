#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#define MAXN 32
static int n;
static int G[MAXN][MAXN];

static long double detG(void){
    static long double M[MAXN][MAXN];
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)M[i][j]=(long double)G[i][j];
    long double d=1.0L;
    for(int k=0;k<n;k++){
        int piv=-1; long double bv=0;
        for(int i=k;i<n;i++){ long double v=fabsl(M[i][k]); if(v>bv){bv=v;piv=i;} }
        if(piv<0||bv==0.0L) return 0.0L;
        if(piv!=k){ for(int j=0;j<n;j++){ long double t=M[k][j];M[k][j]=M[piv][j];M[piv][j]=t;} d=-d; }
        d*=M[k][k];
        long double inv=1.0L/M[k][k];
        for(int i=k+1;i<n;i++){
            long double f=M[i][k]*inv;
            if(f!=0.0L) for(int j=k+1;j<n;j++) M[i][j]-=f*M[k][j];
        }
    }
    return d;
}

int main(int argc,char**argv){
    n=atoi(argv[1]);
    int sweeps=atoi(argv[2]);
    unsigned long long rs=atoi(argv[3])*2654435761ULL+7;
    int d=n-1;
    // init random odd off-diagonals
    for(int i=0;i<n;i++)for(int j=0;j<n;j++) G[i][j]=(i==j)?d:0;
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
        int v;
        do { rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; v=(int)(rs% (unsigned long long)(d)) - (d/2); } while(v%2==0);
        G[i][j]=G[j][i]=v;
    }
    long double cur=fabsl(detG());
    for(int s=0;s<sweeps;s++){
        int improved=0;
        for(int i=0;i<n;i++)for(int j=i+1;j<n;j++){
            int bestv=G[i][j]; long double bestv2=cur;
            for(int v=-(d-1); v<=d-1; v+=2){
                if(v==G[i][j]) continue;
                int old=G[i][j];
                G[i][j]=G[j][i]=v;
                long double t=fabsl(detG());
                if(t>bestv2+1e-6L){ bestv2=t; bestv=v; }
                G[i][j]=G[j][i]=old;
            }
            if(bestv!=G[i][j]){ G[i][j]=G[j][i]=bestv; cur=bestv2; improved=1; }
        }
        if(!improved) break;
    }
    printf("n=%d maxdetG=%.0Lf  sqrt=%.6Lf  (sqrt rounded down %lld)\n",n,cur,sqrtl(cur),(long long)floorl(sqrtl(cur)+1e-6L));
    return 0;
}
