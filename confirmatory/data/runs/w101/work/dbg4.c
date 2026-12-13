#include <stdio.h>
#include <string.h>
static int n=10;
static int L[32][32];
static int pc(int r1,int r2){int p[32],i;for(i=0;i<n;i++)p[L[r1][i]]=L[r2][i];int cnt=0;for(i=0;i<n;i++){int y=p[i];if(y>i&&p[y]==i)cnt++;}return cnt;}
static int total(void){int t=0,r,s;for(r=0;r<n;r++)for(s=r+1;s<n;s++)t+=pc(r,s);return t;}
int main(){
  int m=n/2,r,s,i;
  for(r=0;r<n;r++)for(s=0;s<n;s++){int ii=r/2,b=r%2,jj=s/2,cc=s%2;int k=((ii+(cc?-jj:jj))%m+m)%m;L[r][s]=k*2+((b+cc)%2);}
  for(r=0;r<n;r++){for(s=0;s<n;s++)printf("%d ",L[r][s]);printf("\n");}
  printf("total=%d\n",total());
  /* check latin */
  for(r=0;r<n;r++){int u[32]={0};for(s=0;s<n;s++)u[L[r][s]]++;for(i=0;i<n;i++)if(u[i]!=1)printf("row %d bad\n",r);}
  for(s=0;s<n;s++){int u[32]={0};for(r=0;r<n;r++)u[L[r][s]]++;for(i=0;i<n;i++)if(u[i]!=1)printf("col %d bad\n",s);}
  return 0;
}
