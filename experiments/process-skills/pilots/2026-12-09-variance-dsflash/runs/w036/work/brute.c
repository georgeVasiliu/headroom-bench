#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static int n;
static signed char A[32][32];

// long double LU det
static long double detld(void){
    long double M[32][32];
    for(int i=0;i<n;i++)for(int j=0;j<n;j++)M[i][j]=(long double)A[i][j];
    long double d=1.0L;
    for(int k=0;k<n;k++){
        int piv=-1; long double best=0;
        for(int i=k;i<n;i++){ long double v=fabsl(M[i][k]); if(v>best){best=v;piv=i;} }
        if(piv<0||best<1e-12L) return 0.0L;
        if(piv!=k){ for(int j=0;j<n;j++){ long double t=M[k][j];M[k][j]=M[piv][j];M[piv][j]=t;} d=-d; }
        d*=M[k][k];
        long double inv=1.0L/M[k][k];
        for(int i=k+1;i<n;i++){
            long double f=M[i][k]*inv;
            if(f!=0){ for(int j=k;j<n;j++) M[i][j]-=f*M[k][j]; }
        }
    }
    return d;
}

int main(int argc,char**argv){
    n=atoi(argv[1]);
    int m=n*(n-1);
    long long total=1LL<<m;
    long double best=-1; signed char bestA[32][32];
    for(long long code=0;code<total;code++){
        long long c=code;
        for(int i=0;i<n;i++){ A[i][i]=0; for(int j=0;j<n;j++) if(j!=i){ A[i][j]=(c&1)?1:-1; c>>=1; } }
        long double d=fabsl(detld());
        if(d>best+0.5L){ best=d; memcpy(bestA,A,sizeof(A)); }
    }
    printf("n=%d max=%lld\n",n,(long long)(best+0.5L));
    for(int i=0;i<n;i++){ for(int j=0;j<n;j++) printf("%d ",(int)bestA[i][j]); printf("\n"); }
    return 0;
}
