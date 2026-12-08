#define main oldmain
#include "pack2.c"
#undef main
int main(){ FULL=(1ULL<<N)-1; genShapes(); genPlacements(); buildCand();
  for(int y=0;y<N;y++){int rowzeros=0; for(int x=0;x<N;x++) if(cnt[y*N+x]<=6) rowzeros++; if(rowzeros) printf("row %d: %d cells with cnt<=6\n",y,rowzeros);}
  printf("cnt(0,0)=%d cnt(46,0)=%d cnt(0,46)=%d cnt(46,46)=%d\n",cnt[0],cnt[46],cnt[46*N],cnt[46*N+46]);
  return 0;}
