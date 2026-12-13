#include <stdio.h>
#include <string.h>
int n=6; int L[8][8]; int best=0; long long cnt=0; int bestL[8][8];
int rowm[8],colm[8];
void eval(void){
  int c=0;
  for(int r1=0;r1<n;r1++)for(int r2=r1+1;r2<n;r2++)
    for(int a=0;a<n;a++)for(int b=a+1;b<n;b++)
      if(L[r1][a]==L[r2][b]&&L[r1][b]==L[r2][a])c++;
  cnt++;
  if(c>best){best=c;memcpy(bestL,L,sizeof(L));}
}
void rec(int i,int j){
  if(i==n){eval();return;}
  if(j==n){rec(i+1,1);return;}
  for(int v=0;v<n;v++) if(!(rowm[i]>>v&1)&&!(colm[j]>>v&1)){
    L[i][j]=v;rowm[i]|=1<<v;colm[j]|=1<<v;
    rec(i,j+1);
    rowm[i]^=1<<v;colm[j]^=1<<v;
  }
}
int main(){
  for(int j=0;j<n;j++){L[0][j]=j;}
  for(int i=0;i<n;i++){L[i][0]=i;}
  rowm[0]=(1<<n)-1;
  for(int j=0;j<n;j++)colm[j]=1<<j;
  for(int i=1;i<n;i++)rowm[i]=1<<i;
  rec(1,1);
  printf("reduced=%lld best=%d\n",cnt,best);
  for(int r=0;r<n;r++){for(int c=0;c<n;c++)printf("%d ",bestL[r][c]);printf("\n");}
}
