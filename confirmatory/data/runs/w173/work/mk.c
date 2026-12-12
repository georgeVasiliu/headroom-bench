#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define N 20
int L[N][N];
int main(){
  // group Z5 x (Z2 x Z2) with semidirect: (x,h)*(y,g) = (x + s_h*y mod5, h^g)
  int idx[20]; // map i -> (x,h): x=i/4, h=i%4
  for(int r=0;r<N;r++){
    int x=r/4,h=r%4;
    for(int c=0;c<N;c++){
      int y=c/4,g=c%4;
      int s=(h==0)?1:-1;
      int x2=((x + s*y)%5+5)%5;
      int h2=h^g;
      L[r][c]=x2*4+h2;
    }
  }
  // check latin
  for(int r=0;r<N;r++){int seen[20]={0};for(int c=0;c<N;c++){if(seen[L[r][c]]++){printf("bad row\n");return 1;}}}
  for(int c=0;c<N;c++){int seen[20]={0};for(int r=0;r<N;r++){if(seen[L[r][c]]++){printf("bad col\n");return 1;}}}
  long cnt=0;
  for(int r1=0;r1<N;r1++)for(int r2=r1+1;r2<N;r2++)for(int c1=0;c1<N;c1++)for(int c2=c1+1;c2<N;c2++)
    if(L[r1][c1]==L[r2][c2]&&L[r1][c2]==L[r2][c1])cnt++;
  printf("count=%ld\n",cnt);
  FILE*f=fopen("/work/group.txt","w");
  for(int r=0;r<N;r++){for(int c=0;c<N;c++){fprintf(f,"%d%c",L[r][c],c==N-1?'\n':' ');}}
  fclose(f);
  return 0;
}
