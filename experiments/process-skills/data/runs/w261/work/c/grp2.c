#include <stdio.h>
#include <string.h>
#define N 20
static int L[N][N];
long count_inter(int n){
  long tot=0; int perm[N];
  for(int r1=0;r1<n;r1++)for(int r2=r1+1;r2<n;r2++){
    for(int c=0;c<n;c++) perm[L[r1][c]]=L[r2][c];
    char seen[N]; memset(seen,0,n);
    for(int x=0;x<n;x++) if(!seen[x]){ seen[x]=1; int y=perm[x]; if(perm[y]==x&&y!=x){tot++; seen[y]=1;} else {int z=y; while(z!=x){seen[z]=1; z=perm[z];}} }
  }
  return tot;
}
int main(){
  int n=20;
  /* D10 fixed */
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){
    int x=i,y=j; int res;
    if(x<10&&y<10) res=(x+y)%10;
    else if(x<10&&y>=10) res=10+((x+y-10)%10);
    else if(x>=10&&y<10) res=10+((x-10-y)%10+10)%10;
    else res=((x-10)-(y-10)+10)%10;
    L[i][j]=res;
  }
  int ok=1;
  for(int i=0;i<n;i++){int s[N]={0};for(int j=0;j<n;j++)s[L[i][j]]++;for(int k=0;k<n;k++)if(s[k]!=1)ok=0;}
  for(int j=0;j<n;j++){int s[N]={0};for(int i=0;i<n;i++)s[L[i][j]]++;for(int k=0;k<n;k++)if(s[k]!=1)ok=0;}
  printf("latin=%d D10=%ld\n",ok,count_inter(n));
  return 0;
}
