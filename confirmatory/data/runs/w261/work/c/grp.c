#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#define N 20
static int L[N][N];
long count_inter(int n){
  long tot=0; int perm[N];
  for(int r1=0;r1<n;r1++)for(int r2=r1+1;r2<n;r2++){
    for(int c=0;c<n;c++) perm[L[r1][c]]=L[r2][c];
    char seen[N]; memset(seen,0,n);
    for(int x=0;x<n;x++) if(!seen[x]){ seen[x]=1; int y=perm[x]; if(perm[y]==x&&y!=x){tot++; seen[y]=1;} else {int z=y; while(z!=x){seen[z]=1; z=perm[z];}} }
  }
  return tot;
}
/* group tables: elements 0..n-1 with operation given by table op */
void print(int n){ for(int i=0;i<n;i++){for(int j=0;j<n;j++)printf("%d ",L[i][j]);printf("\n");} }
int main(){
  int n=20;
  /* Z20 */
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)L[i][j]=(i+j)%n;
  printf("Z20: %ld\n",count_inter(n));
  /* Z10 x Z2 : element = 2*a+b? use index i -> (i%10, i/10) */
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){int a=i%10,b=i/10,c=j%10,d=j/10;L[i][j]=((a+c)%10)+10*((b+d)%2);}
  printf("Z10xZ2: %ld\n",count_inter(n));
  /* Z2^2 x Z5 : index i -> (i%4, i/4) */
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){int a=i%4,b=i/4,c=j%4,d=j/4;L[i][j]=((a^c))+4*((b+d)%5);}
  printf("Z2^2xZ5: %ld\n",count_inter(n));
  /* D10 = Z10 rtimes Z2 with reflection: elements 0..9 rotations, 10..19 reflections (a^i b = 10+i) */
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){
    int x=i,y=j; int res;
    if(x<10&&y<10) res=(x+y)%10;
    else if(x<10&&y>=10) res=10+((x+y-10)%10);  /* a^x * a^y b */
    else if(x>=10&&y<10) res=10+((x-10+y)%10);  /* a^x b * a^y = a^{x-y} b */
    else res=((x-10)-(y-10)+10)%10;             /* a^x b * a^y b = a^{x-y} */
    L[i][j]=res;
  }
  printf("D10: %ld\n",count_inter(n));
  /* Dic5 = Z5 rtimes Z4: elements a^i (0..4), a^i b (5..9), a^i b^2(10..14), a^i b^3(15..19); b^4=1,b^2=a^5? use: b a = a^{-1} b, b^2 central order2, b^4=1 */
  /* represent element as (i,k) i in Z5, k in Z4 -> index k*5+i ; multiply (i,k)*(j,l) = (i + (-1)^k j, k+l mod 4) */
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){int k=i/5,ii=i%5,l=j/5,jj=j%5;int s=(k%2)?-jj:jj;L[i][j]=((k+l)%4)*5+((ii+s)%5+5)%5;}
  printf("Dic5: %ld\n",count_inter(n));
  /* Z2 x D5 : index (b, d) b in Z2, d in D5 (order10) */
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){int b1=i/10,d1=i%10,b2=j/10,d2=j%10;int res;int x=d1,y=d2;
    if(x<5&&y<5) res=(x+y)%5; else if(x<5&&y>=5) res=5+((x+y-5)%5); else if(x>=5&&y<5) res=5+((x-5+y)%5); else res=((x-5)-(y-5)+5)%5;
    L[i][j]=((b1+b2)%2)*10+res;}
  printf("Z2xD5: %ld\n",count_inter(n));
  /* Z5 x Z4 */
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){int a=i%5,b=i/5,c=j%5,d=j/5;L[i][j]=((a+c)%5)+5*((b+d)%4);}
  printf("Z5xZ4: %ld\n",count_inter(n));
  return 0;
}
