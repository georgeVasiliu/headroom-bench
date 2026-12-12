#define main oldmain
#include "inter.c"
#undef main
int checkall(int verbose){
  for(int r=0;r<n;r++){ int seen[24]={0}; for(int c=0;c<n;c++){int v=L[r][c]; if(v<0||v>=n||seen[v]){if(verbose)printf("badrow %d c %d v %d\n",r,c,v);return 0;} seen[v]=1;} }
  for(int c=0;c<n;c++){ int seen[24]={0}; for(int r=0;r<n;r++){int v=L[r][c]; if(v<0||v>=n||seen[v]){if(verbose)printf("badcol %d r %d v %d\n",c,r,v);return 0;} seen[v]=1;} }
  for(int r=0;r<n;r++) for(int s=0;s<n;s++) if(posr[r][s]<0){if(verbose)printf("posr miss r %d s %d\n",r,s);return 0;}
  for(int c=0;c<n;c++) for(int s=0;s<n;s++) if(rowpos[c][s]<0){if(verbose)printf("rowpos miss c %d s %d\n",c,s);return 0;}
  return 1;
}
int main(void){
  n=20; rs=12345; for(int i=0;i<20;i++) rnd64();
  init_dihedral();
  for(int it=0;it<200;it++){
    int type=rndint(3);
    int a=rndint(n),b=rndint(n); if(a==b){it--;continue;}
    int c0=rndint(n);
    apply_move(type,a,b,c0);
    if(!checkall(1)){ printf("broke at it %d type %d a %d b %d c0 %d k %d\n",it,type,a,b,c0,lastk); return 0; }
    undo_move();
    if(!checkall(1)){ printf("undo broke at it %d type %d\n",it,type); return 0; }
  }
  printf("200 random moves + undo all ok\n");
  return 0;
}
