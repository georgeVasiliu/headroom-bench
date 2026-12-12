#include <stdio.h>
#include <string.h>
#define N 20
int L[N][N],pos[N][N];
int cyc2(int a,int b){const int*pa=pos[a];const int*Lb=L[b];int cnt=0;
  for(int x=0;x<N;x++){int y=Lb[pa[x]];if(y!=x&&Lb[pa[y]]==x)cnt++;}return cnt>>1;}
int full(void){int t=0;for(int a=0;a<N;a++)for(int b=a+1;b<N;b++)t+=cyc2(a,b);return t;}
int valid(void){
  for(int r=0;r<N;r++){int s[N]={0};for(int c=0;c<N;c++)s[L[r][c]]++;for(int i=0;i<N;i++)if(s[i]!=1)return 0;}
  for(int c=0;c<N;c++){int s[N]={0};for(int r=0;r<N;r++)s[L[r][c]]++;for(int i=0;i<N;i++)if(s[i]!=1)return 0;}
  return 1;}
int main(){
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){int a=i/2,b=i%2,c=j/2,d=j%2;
    int aa=(a+(b?(10-c)%10:c))%10;L[i][j]=2*aa+((b+d)%2);}
  for(int r=0;r<N;r++)for(int c=0;c<N;c++)pos[r][L[r][c]]=c;
  printf("full0=%d valid=%d\n",full(),valid());
  int r1=0,r2=1;int cyc[N],k=0,x=0;
  do{cyc[k++]=x;x=L[r2][pos[r1][x]];}while(x!=0&&k<N);
  printf("k=%d\n",k);
  for(int i=0;i<k;i++){int c=pos[r1][cyc[i]];int t=L[r1][c];L[r1][c]=L[r2][c];L[r2][c]=t;}
  for(int r=0;r<N;r++)for(int c=0;c<N;c++)pos[r][L[r][c]]=c;
  printf("full1=%d valid=%d\n",full(),valid());
  return 0;
}
