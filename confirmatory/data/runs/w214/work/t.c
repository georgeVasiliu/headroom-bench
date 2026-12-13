#include <stdio.h>
#define N 20
int L[N][N];
int main(){ int r,c; for(r=0;r<N;r++) for(c=0;c<N;c++) scanf("%d",&L[r][c]);
 int inv[N][N]; for(r=0;r<N;r++) for(c=0;c<N;c++) inv[r][L[r][c]]=c;
 int tot=0,r2,s;
 for(r=0;r<N;r++) for(s=r+1;s<N;s++){ int t=0; for(c=0;c<N;c++){int x=inv[r][L[s][c]]; if(x!=c&&inv[r][L[s][x]]==c)t++;} t/=2; tot+=t;}
 int bf=0; for(r=0;r<N;r++) for(s=r+1;s<N;s++) for(c=0;c<N;c++) for(r2=c+1;r2<N;r2++) if(L[r][c]==L[s][r2]&&L[r][r2]==L[s][c]) bf++;
 printf("perm %d brute %d\n",tot,bf); }
