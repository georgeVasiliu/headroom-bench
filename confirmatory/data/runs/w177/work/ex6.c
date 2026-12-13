#include <stdio.h>
#include <string.h>
int n; int L[8][8]; long long best=0; int bestL[8][8];
long long cnt(void){long long t=0;for(int a=0;a<n;a++)for(int b=a+1;b<n;b++)for(int c=0;c<n;c++)for(int d=c+1;d<n;d++)if(L[a][c]==L[b][d]&&L[a][d]==L[b][c])t++;return t;}
void rec(int r,int c){
  if(r==n){ NS++; long long t=cnt(); if(t>best){best=t;memcpy(bestL,L,sizeof(L));} return;}
  if(c==n){rec(r+1,1);return;}
  for(int v=0;v<n;v++){
    int ok=1; if(r==0&&c==r&&v!=r)continue; if(c==0&&r>0&&v!=r)continue; if(r==0&&v!=c)continue;
    for(int i=0;i<r;i++) if(L[i][c]==v)ok=0;
    for(int j=0;j<c;j++) if(L[r][j]==v)ok=0;
    if(ok){L[r][c]=v;rec(r,c+1);}
  }
}
int main(int argc,char**argv){ n=atoi(argv[1]); long long NS=0; memset(L,0,sizeof(L)); rec(0,0); printf("n=%d M=%lld\n",n,best); return 0;}
