#include <stdio.h>
#include <string.h>
#define N 20
static int L[N][N];
int main(){
  int n=20;
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){
    int x=i,y=j; int res;
    if(x<10&&y<10) res=(x+y)%10;
    else if(x<10&&y>=10) res=10+((x+y-10)%10);
    else if(x>=10&&y<10) res=10+((x-10+y)%10);
    else res=((x-10)-(y-10)+10)%10;
    L[i][j]=res;
  }
  long tot=0;
  for(int r1=0;r1<n;r1++)for(int r2=r1+1;r2<n;r2++)for(int c1=0;c1<n;c1++)for(int c2=c1+1;c2<n;c2++)
    if(L[r1][c1]==L[r2][c2]&&L[r1][c2]==L[r2][c1])tot++;
  printf("brute D10 = %ld\n",tot);
  /* per row pair, print t for row 0 */
  int cnt=0;
  for(int r2=1;r2<n;r2++){
    int perm[N]; for(int c=0;c<n;c++)perm[L[0][c]]=L[r2][c];
    int t=0; char seen[N]={0};
    for(int x=0;x<n;x++){ if(perm[perm[x]]==x && perm[x]!=x) t++; }
    printf("pair(0,%d) t=%d\n",r2,t/2);
  }
  return 0;
}
