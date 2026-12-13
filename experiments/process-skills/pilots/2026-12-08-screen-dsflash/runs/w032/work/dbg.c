#define main oldmain
#include "pack2.c"
#undef main
int main(){ FULL=(1ULL<<N)-1; genShapes(); genPlacements(); buildCand();
  printf("np=%d shapes=%d\n",np,nshapes);
  int mn=100000,mx=0,zeros=0;
  for(int c=0;c<NC;c++){ if(cnt[c]<mn)mn=cnt[c]; if(cnt[c]>mx)mx=cnt[c]; if(cnt[c]==0)zeros++;}
  printf("cnt min %d max %d zeros %d\n",mn,mx,zeros);
  printf("candStart[0..5] %d %d %d %d\n",candStart[0],candStart[1],candStart[2]);
  return 0;}
