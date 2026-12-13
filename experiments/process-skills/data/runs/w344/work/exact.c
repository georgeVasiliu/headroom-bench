#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

/* exact brute force for small N: E = sum_d sum_m S(d,m)^2 */
static int NN;
static int X[64];
static long long bestE;
static void rec(int i){
    if(i>NN){
        long long e=0;
        for(int d=1;d<=NN;d++){ int t=0; for(int k=d;k<=NN;k+=d){ t+=X[k]; e+=(long long)t*t; } }
        if(e<bestE) bestE=e;
        return;
    }
    X[i]=1; rec(i+1); X[i]=-1; rec(i+1);
}
int main(int argc,char**argv){
    for(NN=2; NN<=22; NN+=2){
        X[1]=1; bestE=1LL<<62;
        clock_t t0=clock();
        rec(2);
        long long lb=0; for(int d=1;d<=NN;d++) lb += (NN/d+1)/2;
        printf("N=%d Eopt=%lld LB=%lld ratio=%.3f  (%.1fs)\n",NN,bestE,lb,(double)bestE/lb,(double)(clock()-t0)/CLOCKS_PER_SEC);
        fflush(stdout);
    }
    return 0;
}
