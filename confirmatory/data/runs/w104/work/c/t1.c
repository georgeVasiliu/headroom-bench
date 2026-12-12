#include "ls.h"
int main(){
  int L[20][20];
  // dihedral D_10: elements (s,i) s in{0,1}, i in Z_10 ; mult (s,i)*(t,j)=(s+t, (-1)^t i + j)
  for(int a=0;a<20;a++)for(int b=0;b<20;b++){
    int s=a/10,i=a%10,t=b/10,j=b%10;
    int ss=(s+t)%2; int ii=((t==0)? i : (10-i)%10)+j; ii%=10;
    L[a][b]=ss*10+ii;
  }
  printf("D20: %d\n",I_count(L)); printL(L,"/work/c/D20.txt");
  // Z20
  for(int a=0;a<20;a++)for(int b=0;b<20;b++) L[a][b]=(a+b)%20;
  printf("Z20: %d\n",I_count(L));
  // Z2xZ10
  for(int a=0;a<20;a++)for(int b=0;b<20;b++){int a1=a/10,a2=a%10,b1=b/10,b2=b%10; L[a][b]=((a1+b1)%2)*10+((a2+b2)%10);}
  printf("Z2xZ10: %d\n",I_count(L));
  // Frobenius order 20: x-> ax+b mod 5, a in {1,2,3,4}
  for(int a=0;a<20;a++)for(int b=0;b<20;b++){
    int a1=a/5+1, a2=a%5, b1=b/5+1, b2=b%5;
    int c1=(a1*b1)%5; int c2=(a1*b2+a2)%5;
    L[a][b]=(c1-1)*5+c2;
  }
  printf("F20: %d\n",I_count(L));
  // Dic5
  // elements r^i s^j, i in Z_10, j in {0,1}, s^2=r^5, s r = r^{-1} s
  // represent as (i,j). (i,0)*(k,l) = (i+k, l); (i,1)*(k,0)=(i-k,1); (i,1)*(k,1)=(i-k+5,0)
  for(int a=0;a<20;a++)for(int b=0;b<20;b++){
    int i=a/2, j=a%2, k=b/2, l=b%2;
    int ii,jj;
    if(j==0){ii=(i+k)%10;jj=l;}
    else { if(l==0){ii=((i-k)%10+10)%10;jj=1;} else {ii=((i-k+5)%10+10)%10;jj=0;} }
    L[a][b]=ii*2+jj;
  }
  printf("Dic5: %d\n",I_count(L));
  return 0;
}
