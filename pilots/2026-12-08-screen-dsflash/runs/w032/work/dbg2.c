#define main oldmain
#include "pack2.c"
#undef main
int main(){ FULL=(1ULL<<N)-1; genShapes(); genPlacements(); buildCand();
  memset(mark,0,sizeof(mark)); memset(rows,0,sizeof(rows));
  placed=0;nodes=0;nodeLimit=1000000;aborted=0;bestPieces=0;
  // replicate root logic
  int bestc=-1,bestv=100000;
  for(int y=0;y<N;y++){uint64_t m=rows[y]; if(m==FULL)continue; uint64_t inv=~m; int base=y*N;
    while(inv){int x=__builtin_ctzll(inv); inv&=inv-1; int c=base+x; int v=cnt[c]; if(v<bestv){bestv=v;bestc=c; if(v<=1)goto found;}}}
  found:
  printf("bestc=%d bestv=%d x=%d y=%d\n",bestc,bestv,bestc%N,bestc/N);
  int s=candStart[bestc],e=candStart[bestc+1];
  printf("cands %d\n",e-s);
  int nv=0;
  for(int i=s;i<e;i++){int q=candList[i]; printf("q=%d cnt=%d rows0=%llu pm0=%llu\n",q,cnt[pcells[q][0]],(unsigned long long)rows[prow[q]],(unsigned long long)pmask[q][0]); nv++;}
  printf("nv=%d\n",nv);
  return 0;}
