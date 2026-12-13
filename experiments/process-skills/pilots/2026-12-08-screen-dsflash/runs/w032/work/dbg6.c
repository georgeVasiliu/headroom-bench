#define main oldmain
#include "pack2.c"
#undef main
int depthtrace=0;
void dfs2(void){
    if(++nodes>nodeLimit){aborted=1;return;}
    int bestc=-1,bestv=100000;
    for(int y=0;y<N;y++){uint64_t m=rows[y]; if(m==FULL)continue; uint64_t inv=(~m)&FULL; int base=y*N;
        while(inv){int x=__builtin_ctzll(inv); inv&=inv-1; int c=base+x; int v=cnt[c]; if(v<bestv){bestv=v;bestc=c; if(v<=1)goto found;}}}
    found:
    if(bestc<0||bestv==0){ printf("dead at depth %d: bestc=(%d,%d) bestv=%d\n",placed,bestc%N,bestc/N,bestv); return;}
    int s=candStart[bestc],e=candStart[bestc+1];
    int nv=0;
    for(int i=s;i<e;i++){int q=candList[i]; if((rows[prow[q]]&pmask[q][0])==0&&(pmask[q][1]==0||(rows[prow[q]+1]&pmask[q][1])==0)&&(pmask[q][2]==0||(rows[prow[q]+2]&pmask[q][2])==0)&&(pmask[q][3]==0||(rows[prow[q]+3]&pmask[q][3])==0)) orderBuf[nv++]=q;}
    if(placed<6) printf("depth %d MRV cell (%d,%d) v=%d nv=%d\n",placed,bestc%N,bestc/N,bestv,nv);
    for(int i=0;i<nv;i++){int p=orderBuf[i]; applyP(p); stackP[placed]=p; placed++; dfs2(); placed--; undoP(p); if(aborted)return;}
}
int main(){ FULL=(1ULL<<N)-1; genShapes(); genPlacements(); buildCand();
  memset(mark,0,sizeof(mark)); memset(rows,0,sizeof(rows));
  rows[0]|=1ULL; rows[0]|=(1ULL<<(N-1)); rows[N-1]|=1ULL; rows[N-1]|=(1ULL<<(N-1));
  buildCand();
  { curmark++; for(int c=0;c<NC;c++){ if(rows[c/N]>>(c%N)&1){ for(int j=candStart[c];j<candStart[c+1];j++){int q=candList[j]; if(mark[q]==curmark)continue; mark[q]=curmark; for(int k=0;k<7;k++)cnt[pcells[q][k]]--;} } } }
  placed=0;nodes=0;nodeLimit=100000;aborted=0;
  dfs2(); printf("nodes %lld\n",nodes);
  return 0;}
