#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 20
typedef struct { int a[N][N]; } LS;
static int pos[N][N];
static int scoreLS(LS *L){
  int tot=0;
  for(int r=0;r<N;r++)for(int r2=r+1;r2<N;r2++){
      for(int c=0;c<N;c++) pos[r][L->a[r][c]]=c;
      for(int c=0;c<N;c++){
        int x=L->a[r][c], y=L->a[r2][c];
        int c2=pos[r][y];
        if(L->a[r2][c2]==x) tot++;
      }
  }
  return tot;
}
static void printLS(LS*L,const char*fn){
  FILE*f=fopen(fn,"w");
  for(int r=0;r<N;r++){for(int c=0;c<N;c++) fprintf(f,"%d%c",L->a[r][c], c==N-1?'\n':' ');}
  fclose(f);
}
int main(int argc,char**argv){
  LS L;
  /* D20 : elements (k,e), k in Z10, e in {0,1}: r^k s^e ; product (k,e)(l,f) = (k+(-1)^e l, e+f mod 2) */
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){
    int k=i%10,e=i/10, l=j%10,f=j/10;
    int nk=((k + (e? -l:l))%10+10)%10;
    int ne=(e+f)%2;
    L.a[i][j]=nk+10*ne;
  }
  printf("D20 score=%d\n",scoreLS(&L));
  printLS(&L,"/work/c/d20.txt");
  return 0;
}
