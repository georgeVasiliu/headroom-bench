#define main oldmain
#include "inter.c"
#undef main
int main(void){
  n=20; rs=12345; for(int i=0;i<20;i++) rnd64();
  init_dihedral();
  int a=5,b=16,c0=19;
  int k=0,x=c0; int cy[24];
  do{ cy[k++]=x; x=rowpos[b][L[x][a]]; }while(x!=c0 && k<24);
  printf("cycle:"); for(int i=0;i<k;i++) printf(" %d",cy[i]); printf("\n");
  for(int i=0;i<k;i++){ int r=cy[i]; printf(" r=%d La=%d Lb=%d\n",r,L[r][a],L[r][b]); }
  printf("posr[8][14]=%d rowpos[14][?]...\n", posr[8][14]);
  apply_move(1,a,b,c0);
  printf("after: posr[8][14]=%d\n",posr[8][14]);
  for(int c=0;c<20;c++) if(posr[8][c]<0) printf(" row8 missing sym %d\n",c);
  for(int s=0;s<20;s++) printf("   s=%d posr=%d L[8][%d]=%d\n",s,posr[8][s],s,L[8][s]);
  return 0;
}
