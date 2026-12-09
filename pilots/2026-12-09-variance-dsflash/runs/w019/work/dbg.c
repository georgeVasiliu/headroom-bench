#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int main(){
  FILE*f=fopen("/work/b10.txt","r");
  int L[10][10];
  for(int i=0;i<10;i++)for(int j=0;j<10;j++) if(fscanf(f,"%d",&L[i][j])!=1) return 1;
  for(int i=0;i<10;i++){for(int j=0;j<10;j++)printf("%2d ",L[i][j]);printf("\n");}
  return 0;
}
