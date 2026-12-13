#define main oldmain
#include "inter.c"
#undef main
int main(int argc,char**argv){
  n=20; rs=999; for(int i=0;i<20;i++) rnd64();
  init_dihedral();
  int a=0,b=1,c0=0;
  /* compute cycle */
  int k=0,x=c0; int cy[24];
  do{ cy[k++]=x; x=posr[b][L[a][x]]; }while(x!=c0 && k<24);
  printf("cycle len %d:",k); for(int i=0;i<k;i++) printf(" %d",cy[i]); printf("\n");
  for(int i=0;i<k;i++) printf("  c=%d La=%d Lb=%d\n",cy[i],L[a][cy[i]],L[b][cy[i]]);
  apply_move(0,a,b,c0);
  printf("row0:"); for(int c=0;c<20;c++) printf(" %d",L[0][c]); printf("\n");
  printf("row1:"); for(int c=0;c<20;c++) printf(" %d",L[1][c]); printf("\n");
  return 0;
}
