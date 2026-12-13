#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int N;
static int x[64];
static long long best;
static int bestx[64];
static long long eval(void){
    long long tot=0;
    for(int d=1;d<=N;d++){ long long s=0; for(int i=d;i<=N;i+=d){ s+=x[i]; tot+=s*s; } }
    return tot;
}
static void rec(int i){
    if(i>N){ long long e=eval(); if(e<best){best=e; memcpy(bestx,x,sizeof(int)*(N+1));} return; }
    x[i]=1; rec(i+1);
    x[i]=-1; rec(i+1);
}
int main(int argc,char**argv){
    N=atoi(argv[1]);
    best=(long long)1e18;
    rec(1);
    printf("N=%d best=%lld  ",N,best);
    for(int i=1;i<=N;i++) putchar(bestx[i]>0?'+':'-');
    putchar('\n');
    return 0;
}
