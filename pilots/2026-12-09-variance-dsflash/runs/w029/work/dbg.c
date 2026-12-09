#include <stdio.h>
#include <stdlib.h>
int n=5;
int L[8][8];
long long nodes=0;
int ok(int r,int c,int v){
    for(int i=0;i<c;i++) if(L[r][i]==v) return 0;
    for(int i=0;i<r;i++) if(L[i][c]==v) return 0;
    return 1;
}
void rec(int pos){
    nodes++;
    if(pos==n*n){printf("complete\n");return;}
    int r=pos/n,c=pos%n;
    if(r==0){L[0][c]=c; rec(pos+1); return;}
    if(c==0){L[r][0]=r; rec(pos+1); return;}
    for(int v=1;v<n;v++) if(ok(r,c,v)){L[r][c]=v; rec(pos+1);}
}
int main(){rec(0);printf("nodes=%lld\n",nodes);return 0;}
