#include <stdlib.h>
// Enumerate reduced Latin squares of order n (n<=6) and find max intercalates.
#include <stdio.h>
#include <string.h>
int n;
int L[8][8];
int best, bestL[8][8];
long long count;

int score(int m, int (*S)[8]){
    int c=0;
    for(int r1=0;r1<m;r1++)for(int r2=r1+1;r2<m;r2++)
    for(int c1=0;c1<m;c1++)for(int c2=c1+1;c2<m;c2++)
        if(S[r1][c1]==S[r2][c2]&&S[r1][c2]==S[r2][c1]) c++;
    return c;
}

int ok(int r,int c,int v){
    for(int i=0;i<c;i++) if(L[r][i]==v) return 0;
    for(int i=0;i<r;i++) if(L[i][c]==v) return 0;
    return 1;
}

void rec(int pos){
    if(pos==n*n){
        count++;
        int s=score(n,L);
        if(s>best){best=s;memcpy(bestL,L,sizeof(L));}
        return;
    }
    int r=pos/n,c=pos%n;
    if(r==0){L[0][c]=c; rec(pos+1); return;}
    if(c==0){L[r][0]=r; rec(pos+1); return;}
    for(int v=0;v<n;v++) if(ok(r,c,v)){L[r][c]=v; rec(pos+1);}
}

int main(int argc,char**argv){
    n=atoi(argv[1]);
    memset(L,0,sizeof(L));
    best=-1;count=0;
    rec(0);
    printf("n=%d reduced=%lld max=%d\n",n,count,best);
    for(int i=0;i<n;i++){for(int j=0;j<n;j++)printf("%d ",bestL[i][j]);printf("\n");}
    return 0;
}
