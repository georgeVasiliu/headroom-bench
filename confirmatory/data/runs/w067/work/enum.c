#include <stdio.h>
#include <stdlib.h>
int n; int L[8][8]; int best=0; long long cnt=0; int bestsq[8][8];
int icount(){
    static int pos[8][8];
    for(int r=0;r<n;r++)for(int s=0;s<n;s++)pos[r][L[r][s]]=s;
    int c2sum=0;
    for(int r1=0;r1<n;r1++)for(int r2=r1+1;r2<n;r2++){
        static int sg[8];
        for(int c=0;c<n;c++) sg[c]=pos[r1][L[r2][c]];
        for(int c=0;c<n;c++) if(sg[c]>c && sg[sg[c]]==c) c2sum++;
    }
    return c2sum;
}
int usedc[8][8]; // usedc[c][sym]
void rec(int r,int c){
    if(r==n){ cnt++; int v=icount(); if(v>best){best=v; for(int i=0;i<n;i++)for(int j=0;j<n;j++)bestsq[i][j]=L[i][j]; } return; }
    if(c==n){ rec(r+1,0); return; }
    if(r==0){ L[r][c]=c; usedc[c][c]=1; rec(r,c+1); usedc[c][c]=0; return; }
    if(c==0){ L[r][c]=r; if(usedc[0][r]) return; usedc[0][r]=1; rec(r,c+1); usedc[0][r]=0; return; }
    for(int s=0;s<n;s++){
        if(usedc[c][s])continue;
        int ok=1; for(int cc=0;cc<c;cc++) if(L[r][cc]==s){ok=0;break;}
        if(!ok)continue;
        L[r][c]=s; usedc[c][s]=1; rec(r,c+1); usedc[c][s]=0;
    }
}
int main(int argc,char**argv){ n=atoi(argv[1]);
    for(int i=0;i<8;i++)for(int j=0;j<8;j++)usedc[i][j]=0;
    rec(0,0);
    printf("n=%d reduced=%lld best=%d\n",n,cnt,best);
    for(int i=0;i<n;i++){for(int j=0;j<n;j++)printf("%d ",bestsq[i][j]);printf("\n");}
    return 0;
}
