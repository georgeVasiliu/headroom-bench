#include <stdio.h>
#define N 20
int L[N][N], inv[N][N];
int pcnt(int r1,int r2){
    int cnt=0;
    for(int s=0;s<N;s++){
        int t=L[r2][inv[r1][s]];
        if(t>s && L[r2][inv[r1][t]]==s) cnt++;
    }
    return cnt;
}
int main(){
    FILE*f=fopen("solution.txt","r");
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)fscanf(f,"%d",&L[i][j]);
    for(int i=0;i<N;i++)for(int j=0;j<N;j++)inv[i][L[i][j]]=j;
    long tot=0;
    for(int i=0;i<N;i++)for(int j=i+1;j<N;j++)tot+=pcnt(i,j);
    printf("C total %ld\n",tot);
    return 0;
}
