#define main oldmain
#include "inter.c"
#undef main
int checkall(void){
  for(int r=0;r<n;r++){ int seen[24]={0}; for(int c=0;c<n;c++){int v=L[r][c]; if(v<0||v>=n||seen[v]){printf("badrow %d c %d v %d\n",r,c,v);return 0;} seen[v]=1;} }
  for(int c=0;c<n;c++){ int seen[24]={0}; for(int r=0;r<n;r++){int v=L[r][c]; if(v<0||v>=n||seen[v]){printf("badcol %d r %d v %d\n",c,r,v);return 0;} seen[v]=1;} }
  return 1;
}
int main(void){
  n=20; rs=12345; for(int i=0;i<20;i++) rnd64();
  init_dihedral();
  printf("start ok=%d\n",checkall());
  int a=rndint(n),b=rndint(n);
  while(a==b) b=rndint(n);
  int c0=rndint(n);
  printf("a=%d b=%d c0=%d\n",a,b,c0);
  apply_move(0,a,b,c0);
  printf("after k=%d ok=%d\n",lastk,checkall());
  for(int c=0;c<20;c++) printf("c=%d La=%d Lb=%d\n",c,L[a][c],L[b][c]);
  return 0;
}
