#define NB 12
#include "bblib.c"
int main(){
  FULLMASK=(1ULL<<N)-1; buildOrient(); buildPl();
  printf("norient=%d npl=%d\n",norient,npl);
  printf("cellpln[0]=%d cellpln[1]=%d cellpln[100]=%d cellpln[143]=%d\n",cellpln[0],cellpln[1],cellpln[100],cellpln[143]);
  for(int i=0;i<5&&i<cellpln[0];i++){int id=cellpl[0][i];printf("pl %d:",id);for(int k=0;k<7;k++)printf(" (%d,%d)",pls[id].r[k],pls[id].c[k]);printf("\n");}
  return 0;
}
