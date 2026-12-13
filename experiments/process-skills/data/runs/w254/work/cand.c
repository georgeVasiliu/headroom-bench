#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 20

int L[N][N];

int score(void){
  int cnt=0;
  for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++){
    for(int c1=0;c1<N;c1++)for(int c2=c1+1;c2<N;c2++)
      if(L[r1][c1]==L[r2][c2]&&L[r1][c2]==L[r2][c1])cnt++;
  }
  return cnt;
}
int check(void){
  for(int i=0;i<N;i++){int s1=0,s2=0;for(int j=0;j<N;j++){s1|=1<<L[i][j];s2|=1<<L[j][i];}
    if(s1!=0xFFFFF||s2!=0xFFFFF)return 0;}
  return 1;
}
void report(const char*name){
  if(!check()){printf("%-28s INVALID\n",name);return;}
  printf("%-28s %d\n",name,score());
}
/* group tables */
void build_z20(){for(int i=0;i<N;i++)for(int j=0;j<N;j++)L[i][j]=(i+j)%20;}
void build_z2z10(){for(int i=0;i<N;i++)for(int j=0;j<N;j++){
  int a=i%2,b=i/2,c=j%2,d=j/2; L[i][j]=((a+c)%2)*10+(b+d)%10;}}
void build_D20(){ /* elements (r^i, s^j) i<10,j<2 ; mult: (a,b)(c,d)=(a+ (b?(-c):c), b+d) */
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){
    int a=i%10,b=i/10,c=j%10,d=j/10;
    int e=(a + ((b?-c:c)%10+10)%10)%10, f=(b+d)%2;
    L[i][j]=e+f*10;}}
void build_F20(){ /* Z5 x| Z4, action x->2x */
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){
    int a=i%5,b=i/5,c=j%5,d=j/5;
    int p=1;for(int k=0;k<b;k++)p=p*2%5;
    L[i][j]=((a+p*c)%5)+5*((b+d)%4);}}
void build_Dic5(){ /* a^i x^j, i<10, j<2, a^10=1, x^2=a^5, x^-1 a x = a^-1 */
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){
    int a=i%10,b=i/10,c=j%10,d=j/10;
    int e,f;
    if(b==0){ e=(a+c)%10; f=d; }
    else { /* x * (a^c x^d) = x a^c x^d = (x a^c x^-1) x^{d+1} = a^{-c} x^{d+1} */
      e=((-c)%10+10)%10; f=(d+1)%2; if(f==0) e=(e+5)%10; /* x^2=a^5 */
    }
    L[i][j]=e+f*10;}}
/* product of order-4 square with order-5 */
void build_prod45(int kind4,int kind5){
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){
    int a=i/5,b=i%5,c=j/5,d=j%5;
    int p,q;
    if(kind4==0){p=(a+c)%4;} else {int x1=a%2,y1=a/2,x2=c%2,y2=c/2;p=((x1+x2)%2)+2*((y1+y2)%2);}
    if(kind5==0){q=(b+d)%5;} else {q=(b+d)%5;}
    L[i][j]=p*5+q;}}
/* inflation of order10 by 2 : L[(i,a)][(j,b)] = (M[i][j], a+b) */
int M10[10][10];
void build_inflate2(int kind){
  for(int i=0;i<10;i++)for(int j=0;j<10;j++){
    if(kind==0)M10[i][j]=(i+j)%10;
    else {int a=i%5,b=i/5,c=j%5,d=j/5; int e=(a+((b?-c:c)%5+5)%5)%5; M10[i][j]=e+5*((b+d)%2);}
  }
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){
    int a=i%10,b=i/10,c=j%10,d=j/10;
    L[i][j]=M10[a][c]*2+((b+d)%2);}}
void build_inflate2b(int kind){ /* inflate order10 with rows (i,a) but block rows: a = i/10 */
  for(int i=0;i<10;i++)for(int j=0;j<10;j++){
    if(kind==0)M10[i][j]=(i+j)%10;
    else {int a=i%5,b=i/5,c=j%5,d=j/5; int e=(a+((b?-c:c)%5+5)%5)%5; M10[i][j]=e+5*((b+d)%2);}
  }
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){
    int a=i/2,b=i%2,c=j/2,d=j%2;
    L[i][j]=M10[a][c]*2+((b+d)%2);}}
void build_zinflate10(void){ /* order 20 as inflation of order 10 by 2 in symbol only, Z5xZ4 style */
  /* rows (i,a) i<5,a<4? use M5 */
}
int main(){
  build_z20(); report("Z20");
  build_z2z10(); report("Z2xZ10");
  build_D20(); report("D20");
  build_F20(); report("F20");
  build_Dic5(); report("Dic5");
  build_prod45(0,0); report("prod Z4 x Z5");
  build_prod45(1,0); report("prod V4 x Z5");
  build_inflate2(0); report("inflate2 Z10");
  build_inflate2(1); report("inflate2 D10");
  build_inflate2b(0); report("inflate2b Z10");
  build_inflate2b(1); report("inflate2b D10");
  return 0;
}
