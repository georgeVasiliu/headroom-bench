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
  /* latin check */
  int ok=1;
  for(int i=0;i<n;i++){int s[N]={0};for(int j=0;j<n;j++)s[L[i][j]]++;for(int k=0;k<n;k++)if(s[k]!=1)ok=0;}
  for(int j=0;j<n;j++){int s[N]={0};for(int i=0;i<n;i++)s[L[i][j]]++;for(int k=0;k<n;k++)if(s[k]!=1)ok=0;}
  printf("latin=%d\n",ok);
  for(int i=0;i<n;i++){for(int j=0;j<n;j++)printf("%2d ",L[i][j]);printf("\n");}
  /* check order-2 elements: which i have L[i][i]==0 */
  for(int i=0;i<n;i++) if(L[i][i]==0) printf("involution-ish %d\n",i);
  return 0;
}
