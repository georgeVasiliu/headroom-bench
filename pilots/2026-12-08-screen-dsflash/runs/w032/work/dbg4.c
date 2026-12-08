#define main oldmain
#include "pack2.c"
#undef main
int verify_cnt(void){
  int bad=0;
  for(int c=0;c<NC;c++){
    int real=0;
    for(int j=candStart[c];j<candStart[c+1];j++){
      int q=candList[j]; int ok=1;
      for(int k=0;k<7;k++){ int cc=pcells[q][k]; if(rows[cc/N]>>(cc%N)&1){ok=0;break;} }
      if(ok)real++;
    }
    if(real!=cnt[c]){bad++; if(bad<5)printf("cell (%d,%d): cnt=%d real=%d\n",c%N,c/N,cnt[c],real);}
  }
  return bad;
}
int main(){ FULL=(1ULL<<N)-1; genShapes(); genPlacements(); buildCand();
  memset(mark,0,sizeof(mark)); memset(rows,0,sizeof(rows));
  printf("bad at start: %d\n",verify_cnt());
  int p=0; applyP(p);
  printf("bad after p0: %d\n",verify_cnt());
  // count root candidates
  int mn=100000,mc=-1;
  for(int c=0;c<NC;c++) if(cnt[c]<mn){mn=cnt[c];mc=c;}
  printf("min cnt %d at (%d,%d)\n",mn,mc%N,mc/N);
  return 0;}
