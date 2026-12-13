#include <stdio.h>
int M[10][10],L[20][20];
int main(){
 for(int i=0;i<10;i++)for(int j=0;j<10;j++){int a=i%5,b=i/5,c=j%5,d=j/5;int e=(a+((b?-c:c)%5+5)%5)%5;M[i][j]=e+5*((b+d)%2);}
 for(int i=0;i<20;i++)for(int j=0;j<20;j++){int a=i%10,b=i/10,c=j%10,d=j/10;L[i][j]=M[a][c]*2+((b+d)%2);}
 int cnt=0,ci=0,cj=0,cb=0;
 for(int r1=0;r1<20;r1++)for(int r2=r1+1;r2<20;r2++)
  for(int c1=0;c1<20;c1++)for(int c2=c1+1;c2<20;c2++)
   if(L[r1][c1]==L[r2][c2]&&L[r1][c2]==L[r2][c1]){cnt++;
     int i1=r1%10,i2=r2%10,j1=c1%10,j2=c2%10;
     if(i1==i2&&j1==j2)ci++; else if(i1!=i2&&j1!=j2)cj++; else cb++;}
 printf("total=%d sameBoth=%d diffBoth=%d other=%d\n",cnt,ci,cj,cb);
 return 0;}
