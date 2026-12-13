#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 20
int L[N][N];
int cntic(){
  int c=0;
  for(int r=0;r<N;r++)for(int s=r+1;s<N;s++){
    int pos[N]; for(int x=0;x<N;x++)pos[L[s][x]]=x;
    for(int x=0;x<N;x++){int t=pos[L[r][x]]; if(t>x&&pos[L[r][t]]==x)c++;}
  }
  return c;
}
int islat(){
  for(int r=0;r<N;r++){int m[N]={0};for(int c=0;c<N;c++)if(m[L[r][c]]++)return 0;}
  for(int c=0;c<N;c++){int m[N]={0};for(int r=0;r<N;r++)if(m[L[r][c]]++)return 0;}
  return 1;
}
// row idx = a*10+i
int best=-1; int bf[4]; int bmode;
int main(){
  int f[4];
  for(int mode=0;mode<5;mode++){
    best=-1;
    for(int f0=0;f0<10;f0++)for(int f1=0;f1<10;f1++)for(int f2=0;f2<10;f2++)for(int f3=0;f3<10;f3++){
      f[0]=f0;f[1]=f1;f[2]=f2;f[3]=f3;
      for(int a=0;a<2;a++)for(int i=0;i<10;i++)for(int b=0;b<2;b++)for(int j=0;j<10;j++){
        int sa,sb;
        switch(mode){
          case 0: sa=1;sb=1;break;
          case 1: sa=(a==0?1:-1);sb=1;break;
          case 2: sa=1;sb=(a==0?1:-1);break;
          case 3: sa=((a+b)%2==0?1:-1);sb=1;break;
          default: sa=1;sb=((a+b)%2==0?1:-1);break;
        }
        int v=((sa*i+sb*j)%10+10)%10;
        v=(v+f[a*2+b])%10;
        L[a*10+i][b*10+j]= (a+b)%2*10 + v;
      }
      if(!islat())continue;
      int c=cntic();
      if(c>best){best=c; memcpy(bf,f,sizeof f); bmode=mode;}
    }
    printf("mode %d best %d f=%d %d %d %d\n",mode,best,bf[0],bf[1],bf[2],bf[3]);
  }
  return 0;
}
