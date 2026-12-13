#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 20
int L[N][N];
int pos[N][N]; // pos[row][sym]=col
int intercalates(int n){
    int cnt=0;
    for(int r=0;r<n;r++)for(int s=0;s<n;s++)pos[r][L[r][s]]=s;
    for(int r1=0;r1<n;r1++)for(int r2=r1+1;r2<n;r2++){
        int seen[N]; for(int i=0;i<n;i++)seen[i]=-1;
        // sigma(c) = pos[r1][L[r2][c]]
        for(int c=0;c<n;c++){ int c2=pos[r1][L[r2][c]]; seen[c]=c2; }
        for(int c=0;c<n;c++){ int c2=seen[c]; if(c2>c && seen[c2]==c) cnt++; }
    }
    return cnt;
}
int main(int argc,char**argv){
    FILE*f=fopen(argv[1],"r"); int n=atoi(argv[2]);
    for(int r=0;r<n;r++)for(int c=0;c<n;c++) if(fscanf(f,"%d",&L[r][c])!=1) return 1;
    fclose(f);
    printf("%d\n",intercalates(n));
    return 0;
}
