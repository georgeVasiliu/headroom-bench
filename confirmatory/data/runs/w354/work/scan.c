#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define N 650
static int M[N+1], off[N+1];
static int S[10000];
int main(int argc,char**argv){
    off[1]=0; for(int d=1;d<=N;d++){M[d]=N/d; if(d>1) off[d]=off[d-1]+M[d-1];}
    double a0=atof(argv[1]), a1=atof(argv[2]); long long nsteps=atoll(argv[3]);
    double b0=argc>4?atof(argv[4]):0.0, b1=argc>5?atof(argv[5]):0.0;
    double bestE=1e18, besta=0, bestb=0;
    for(long long s=0;s<nsteps;s++){
        double al=a0+(a1-a0)*(double)s/(double)nsteps;
        double be=(b0==b1)?b0:b0+(b1-b0)*(double)s/(double)nsteps;
        long long E=0;
        for(int d=1;d<=N;d++){
            long long sum=0; int k=0;
            for(int m=1;m<=M[d];m++){ double v=al*(double)(m*d)+be; long long f=(long long)floor(v);
                int sgn = (f&1)?-1:1; sum+=sgn; k++; E+=sum*sum; }
        }
        if(E<bestE){ bestE=(double)E; besta=al; bestb=be; }
    }
    printf("best alpha=%.17g beta=%.17g E=%.0f score=%.0f\n",besta,bestb,bestE,1e9/bestE);
    return 0;
}
