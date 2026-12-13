#define main oldmain
#include "pack2.c"
#undef main
int main(){ FULL=(1ULL<<N)-1; genShapes(); genPlacements(); buildCand();
  memset(mark,0,sizeof(mark)); memset(rows,0,sizeof(rows));
  int p=0; // placement 0
  printf("placing p0: cells"); for(int i=0;i<7;i++)printf(" (%d,%d)",pcells[p][i]%N,pcells[p][i]/N); printf("\n");
  applyP(p);
  int zeros=0; 
  for(int y=0;y<N;y++){uint64_t inv=(~rows[y])&FULL; int base=y*N;
    while(inv){int x=__builtin_ctzll(inv); inv&=inv-1; int c=base+x; if(cnt[c]==0){zeros++; if(zeros<10)printf("zero at (%d,%d)\n",x,y);}}}
  printf("zeros=%d\n",zeros);
  return 0;}
