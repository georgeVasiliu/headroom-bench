#include <stdio.h>
#include <string.h>
#define N 20
int L[N][N];
int cnt=0;
void count(){
  cnt=0;
  for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++){
    int p[N]; for(int c=0;c<N;c++) p[L[r1][c]]=L[r2][c];
    int seen[N]; memset(seen,0,sizeof(seen)); int tc=0;
    for(int x=0;x<N;x++) if(!seen[x]){int len=0,y=x;while(!seen[y]){seen[y]=1;y=p[y];len++;} if(len==2)tc++;}
    cnt+=tc;
  }
}
int main(){
  // k=2 construction, m=10
  for(int a=0;a<2;a++)for(int i=0;i<10;i++)for(int b=0;b<2;b++)for(int j=0;j<10;j++){
    int g = (a==b)? ((i+j)%10) : ((i-j+10)%10);
    L[a*10+i][b*10+j] = (a^b)*10 + g;
  }
  count(); printf("total %d\n",cnt);
  // breakdown: pairs of rows both in same block vs cross
  int inb=0,cross=0;
  for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++){
    int p[N]; for(int c=0;c<N;c++) p[L[r1][c]]=L[r2][c];
    int seen[N]; memset(seen,0,sizeof(seen)); int tc=0;
    for(int x=0;x<N;x++) if(!seen[x]){int len=0,y=x;while(!seen[y]){seen[y]=1;y=p[y];len++;} if(len==2)tc++;}
    if(r1/10==r2/10) inb+=tc; else cross+=tc;
  }
  printf("within-rowblock %d cross %d\n",inb,cross);
  FILE*f=fopen("k2.txt","w");
  for(int r=0;r<N;r++){for(int c=0;c<N;c++)fprintf(f,c?" %d":"%d",L[r][c]);fprintf(f,"\n");}
  fclose(f);
  return 0;
}
