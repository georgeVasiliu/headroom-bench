#include <stdio.h>
#include <stdlib.h>
int n, x[64], best, p[64], L[64], divs[64][16], nd[64];
int bx[64];
void dfs(int i,int E){
  if(i>n){ if(E<best){best=E;for(int j=1;j<=n;j++)bx[j]=x[j];} return;}
  for(int s=0;s<2;s++){
    int v=s?-1:1; if(i==1) v=1;
    x[i]=v; int dE=0;
    for(int t=0;t<nd[i];t++){int d=divs[i][t]; p[d]+=v; dE+=p[d]*p[d];}
    dfs(i+1,E+dE);
    for(int t=0;t<nd[i];t++){int d=divs[i][t]; p[d]-=v;}
    if(i==1)break;
  }
}
int main(int c,char**a){
  for(n=27;n<=28;n++){
    for(int d=1;d<=n;d++){p[d]=0;nd[d]=0;for(int k=1;k<=d;k++)if(d%k==0)divs[d][nd[d]++]=k;}
    best=1<<30; dfs(1,0);
    int lb=0; for(int d=1;d<=n;d++) lb+=(n/d+1)/2;
    printf("n=%d Eopt=%d lb=%d ratio=%.2f  seq=",n,best,lb,(double)best/lb);
    for(int j=1;j<=n;j++)putchar(bx[j]>0?'+':'-'); printf("\n");
  }
}
