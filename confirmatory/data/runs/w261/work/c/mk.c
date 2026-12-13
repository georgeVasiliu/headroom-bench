#include <stdio.h>
int main(){
  int n=20;int L[20][20];
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){
    int x=i,y=j; int res;
    if(x<10&&y<10) res=(x+y)%10;
    else if(x<10&&y>=10) res=10+((x+y-10)%10);
    else if(x>=10&&y<10) res=10+((x-10-y)%10+10)%10;
    else res=((x-10)-(y-10)+10)%10;
    L[i][j]=res;
  }
  FILE*f=fopen("/work/d10.txt","w");
  for(int i=0;i<n;i++){for(int j=0;j<n;j++)fprintf(f,j?" %d":"%d",L[i][j]);fprintf(f,"\n");}
  fclose(f);
  return 0;
}
