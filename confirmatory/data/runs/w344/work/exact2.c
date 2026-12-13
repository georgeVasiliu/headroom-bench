#include <stdio.h>
#include <string.h>
static int NN; static int X[64],BX[64]; static long long bestE;
static void rec(int i){
    if(i>NN){ long long e=0;
        for(int d=1;d<=NN;d++){ int t=0; for(int k=d;k<=NN;k+=d){ t+=X[k]; e+=(long long)t*t; } }
        if(e<bestE){ bestE=e; memcpy(BX,X,sizeof(X)); } return; }
    X[i]=1; rec(i+1); X[i]=-1; rec(i+1);
}
int main(void){
    for(NN=8; NN<=22; NN+=2){
        X[1]=1; bestE=1LL<<62; rec(2);
        printf("N=%2d E=%lld : ",NN,bestE);
        for(int i=1;i<=NN;i++) putchar(BX[i]>0?'+':'-');
        printf("\n");
    }
    return 0;
}
