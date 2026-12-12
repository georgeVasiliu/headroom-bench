#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 20

void printL(int L[N][N], const char*name){
  FILE*f=fopen(name,"w");
  for(int i=0;i<N;i++){for(int j=0;j<N;j++){fprintf(f,"%d%c",L[i][j], j==N-1?'\n':' ');}}
  fclose(f);
}
int countAll(int L[N][N]){
  int tot=0;
  for(int r=0;r<N;r++)for(int s=r+1;s<N;s++){
    for(int c=0;c<N;c++)for(int d=c+1;d<N;d++){
      if(L[r][c]==L[s][d]&&L[r][d]==L[s][c])tot++;
    }
  }
  return tot;
}
int main(){
  int L[N][N];
  // D_10 : elements (a,i) a in 0..1, i in 0..9 ; index = a*10+i
  // product (a,i)*(b,j) = ((a+b)%2, ((-1)^b*i + j) mod 10)
  for(int a=0;a<2;a++)for(int i=0;i<10;i++)for(int b=0;b<2;b++)for(int j=0;j<10;j++){
    int A=a*10+i,B=b*10+j;
    int c=(a+b)%2;
    int k=((b==0? i : -i)+j)%10; if(k<0)k+=10;
    L[A][B]=c*10+k;
  }
  printf("D10 = %d\n",countAll(L));
  printL(L,"seed_D10.txt");
  // Z_2 x Z_10 additive
  for(int a=0;a<2;a++)for(int i=0;i<10;i++)for(int b=0;b<2;b++)for(int j=0;j<10;j++){
    L[a*10+i][b*10+j]=((a+b)%2)*10+((i+j)%10);
  }
  printf("Z2xZ10 = %d\n",countAll(L));
  printL(L,"seed_Z2Z10.txt");
  // cyclic
  for(int i=0;i<N;i++)for(int j=0;j<N;j++)L[i][j]=(i+j)%N;
  printf("cyclic = %d\n",countAll(L));
  printL(L,"seed_cyc.txt");
  return 0;
}
