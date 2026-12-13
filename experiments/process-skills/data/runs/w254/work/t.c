#include <stdio.h>
int M[10][10];
int tscore(int n){int c=0;for(int r1=0;r1<n;r1++)for(int r2=r1+1;r2<n;r2++)for(int c1=0;c1<n;c1++)for(int c2=c1+1;c2<n;c2++)if(M[r1][c1]==M[r2][c2]&&M[r1][c2]==M[r2][c1])c++;return c;}
int main(){
 for(int i=0;i<10;i++)for(int j=0;j<10;j++){int a=i%5,b=i/5,c=j%5,d=j/5;int e=(a+((b?-c:c)%5+5)%5)%5;M[i][j]=e+5*((b+d)%2);}
 printf("T(D10-ish)=%d\n",tscore(10));
 /* count row pairs with t=5 */
 for(int r1=0;r1<10;r1++)for(int r2=r1+1;r2<10;r2++){int t=0;
   for(int c1=0;c1<10;c1++)for(int c2=c1+1;c2<10;c2++)if(M[r1][c1]==M[r2][c2]&&M[r1][c2]==M[r2][c1])t++;
   if(t)printf("pair %d %d t=%d\n",r1,r2,t);}
 return 0;}
