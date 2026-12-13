#include <stdio.h>
#include <stdlib.h>
#define MAXN 20
int n=20; int L[MAXN][MAXN];
int main(){
  int m=n/2;
  for(int i=0;i<m;i++)for(int a=0;a<2;a++)for(int j=0;j<m;j++)for(int b=0;b<2;b++){
    int idx_r=i*2+a, idx_c=j*2+b;
    int p=(a==0)?(i+j)%m:((i-j)%m+m)%m;
    L[idx_r][idx_c]=p*2+(a+b)%2;
  }
  for(int r=0;r<n;r++){for(int c=0;c<n;c++)printf("%d ",L[r][c]);printf("\n");}
  // column check
  for(int a=0;a<n;a++)for(int b=0;b<n;b++){ if(a==b) continue;
    int pos2[MAXN],p[MAXN];
    for(int r=0;r<n;r++) pos2[L[r][a]]=r;
    for(int r=0;r<n;r++) p[r]=pos2[L[r][b]];
    int seen[MAXN]={0}; int bad=0;
    for(int r=0;r<n;r++){ if(seen[p[r]]++) bad=1; }
    if(bad){printf("BAD col %d %d\n",a,b);}
  }
  return 0;
}
