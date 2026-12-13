#include <stdio.h>
#include <stdlib.h>
int n;
int L[10][10];
int colused[10][10];
long long cnt=0; int maxi=-1; int bestL[10][10];
int icount(){
  int t=0;
  for(int a=0;a<n;a++)for(int b=a+1;b<n;b++){
    int pa[10];
    for(int c=0;c<n;c++)pa[L[a][c]]=c;
    for(int x=0;x<n;x++){int y=L[b][pa[x]]; if(y>x && L[b][pa[y]]==x)t++;}
  }
  return t;
}
void rec(int r,int c){
  if(r==n){ int t=icount(); cnt++; if(t>maxi){maxi=t; for(int i=0;i<n;i++)for(int j=0;j<n;j++)bestL[i][j]=L[i][j];} return; }
  if(c==n){ rec(r+1,1); return; }
  for(int v=0;v<n;v++){
    int ok=1;
    for(int j=0;j<c;j++) if(L[r][j]==v){ok=0;break;}
    if(!ok)continue;
    if(colused[c][v])continue;
    L[r][c]=v; colused[c][v]=1;
    rec(r,c+1);
    colused[c][v]=0;
  }
}
int main(int argc,char**argv){
  n=atoi(argv[1]);
  for(int i=0;i<n;i++){L[0][i]=i; L[i][0]=i;}
  for(int c=0;c<n;c++) colused[c][c]=1;
  rec(1,1);
  printf("n=%d count=%lld max=%d\n",n,cnt,maxi);
  for(int i=0;i<n;i++){for(int j=0;j<n;j++)printf("%d ",bestL[i][j]);printf("\n");}
  return 0;
}
