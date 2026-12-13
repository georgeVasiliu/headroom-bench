#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define N 47
#define MAXP 30000
typedef unsigned long long u64;
static inline int ctz(u64 x){return __builtin_ctzll(x);}
static unsigned int rs=2463534242u;
static inline unsigned int rnd(){ rs^=rs<<13; rs^=rs>>17; rs^=rs<<5; return rs;}
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }
static double rndf(){ return (rnd()>>8)*(1.0/16777216.0); }
typedef struct { signed char cx[7], cy[7]; u64 rm[4]; int y0; } Place;
static Place pl[MAXP]; static int npl=0;
static int cstart[N*N+1]; static int *clist=NULL;
static u64 occ[N]; static int placedAt[N*N];
static int baseP[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int ori[8][7][2]; static int nori=0;
static void norm7(int c[7][2],int out[7][2]){int mx=999,my=999;for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}for(int i=0;i<7;i++){out[i][0]=c[i][0]-mx;out[i][1]=c[i][1]-my;}for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){int t=out[i][0];out[i][0]=out[j][0];out[j][0]=t;t=out[i][1];out[i][1]=out[j][1];out[j][1]=t;}}
static void genOrients(){int cur[7][2],tmp[7][2],n[7][2],m[7][2];memcpy(cur,baseP,sizeof(cur));int k=0;
 for(int r=0;r<4;r++){for(int i=0;i<7;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}memcpy(cur,tmp,sizeof(cur));
  norm7(cur,n);int dup=0;for(int q=0;q<k;q++){int s=1;for(int i=0;i<7;i++)if(ori[q][i][0]!=n[i][0]||ori[q][i][1]!=n[i][1]){s=0;break;}if(s){dup=1;break;}}
  if(!dup){memcpy(ori[k],n,sizeof(n));k++;}
  for(int i=0;i<7;i++){m[i][0]=-cur[i][0];m[i][1]=cur[i][1];}norm7(m,n);dup=0;
  for(int q=0;q<k;q++){int s=1;for(int i=0;i<7;i++)if(ori[q][i][0]!=n[i][0]||ori[q][i][1]!=n[i][1]){s=0;break;}if(s){dup=1;break;}}
  if(!dup){memcpy(ori[k],n,sizeof(n));k++;}}
 nori=k;}
static void genPlacements(){
  npl=0;
  for(int o=0;o<nori;o++){int w=0,h=0;for(int i=0;i<7;i++){if(ori[o][i][0]+1>w)w=ori[o][i][0]+1;if(ori[o][i][1]+1>h)h=ori[o][i][1]+1;}
    for(int dx=0;dx+w<=N;dx++)for(int dy=0;dy+h<=N;dy++){Place*p=&pl[npl];p->y0=dy;memset(p->rm,0,sizeof(p->rm));
      for(int i=0;i<7;i++){int x=dx+ori[o][i][0],y=dy+ori[o][i][1];p->cx[i]=x;p->cy[i]=y;p->rm[y-dy]|=1ULL<<x;}npl++;}}
  int *cnt=calloc(N*N+1,sizeof(int));
  for(int i=0;i<npl;i++)for(int k=0;k<7;k++)cnt[pl[i].cy[k]*N+pl[i].cx[k]]++;
  cstart[0]=0;for(int i=0;i<N*N;i++)cstart[i+1]=cstart[i]+cnt[i];
  clist=malloc(sizeof(int)*cstart[N*N]);int*pos=malloc(sizeof(int)*N*N);memcpy(pos,cstart,sizeof(int)*N*N);
  for(int i=0;i<npl;i++)for(int k=0;k<7;k++){int c=pl[i].cy[k]*N+pl[i].cx[k];clist[pos[c]++]=i;}
  free(cnt);free(pos);}
static inline int fits(int id){Place*p=&pl[id];for(int k=0;k<4;k++)if(p->rm[k]&occ[p->y0+k])return 0;return 1;}
static inline void putP(int id,int val){Place*p=&pl[id];for(int k=0;k<4;k++)occ[p->y0+k]^=p->rm[k];for(int k=0;k<7;k++)placedAt[p->cy[k]*N+p->cx[k]]=val?id:-1;}
static int curIds[600];static int curN=0;
static int bestIds[600];static int bestN=0;
static void saveBest(const char*path){char tmp[256];snprintf(tmp,sizeof(tmp),"%s.tmp",path);FILE*f=fopen(tmp,"w");if(!f)return;
  for(int i=0;i<bestN;i++){Place*p=&pl[bestIds[i]];for(int k=0;k<7;k++)fprintf(f,"%d %d%c",p->cx[k],p->cy[k],k==6?'\n':' ');}fclose(f);rename(tmp,path);}
static void clearBoard(){memset(occ,0,sizeof(occ));for(int i=0;i<N*N;i++)placedAt[i]=-1;curN=0;}
static int findPlace(int cells[7][2]){int y0=999;for(int i=0;i<7;i++)if(cells[i][1]<y0)y0=cells[i][1];
  for(int i=0;i<npl;i++){Place*p=&pl[i];if(p->y0!=y0)continue;int ok=1;
    for(int k=0;k<7;k++){int f=0;for(int j=0;j<7;j++)if(p->cx[j]==cells[k][0]&&p->cy[j]==cells[k][1]){f=1;break;}if(!f){ok=0;break;}}
    if(ok)return i;}return -1;}
static int pat[14][7][2]={
 {{0,0},{1,0},{2,0},{3,0},{0,12},{1,12},{1,13}},{{0,11},{4,11},{5,11},{6,11},{6,12},{0,13},{6,13}},
 {{2,10},{3,10},{3,11},{2,12},{3,12},{4,12},{5,12}},{{0,9},{1,9},{2,9},{6,9},{1,10},{1,11},{2,11}},
 {{4,8},{5,8},{5,9},{0,10},{4,10},{5,10},{6,10}},{{1,7},{2,7},{3,7},{4,7},{3,8},{3,9},{4,9}},
 {{0,6},{6,6},{0,7},{0,8},{1,8},{2,8},{6,8}},{{3,5},{4,5},{5,5},{6,5},{5,6},{5,7},{6,7}},
 {{1,4},{2,4},{2,5},{1,6},{2,6},{3,6},{4,6}},{{0,3},{1,3},{5,3},{6,3},{0,4},{0,5},{1,5}},
 {{3,2},{4,2},{4,3},{3,4},{4,4},{5,4},{6,4}},{{5,0},{6,0},{6,1},{0,2},{1,2},{5,2},{6,2}},
 {{0,1},{1,1},{2,1},{3,1},{2,2},{2,3},{3,3}},{{4,0},{4,1},{5,1},{2,13},{3,13},{4,13},{5,13}}};
static int patternFill(int a,int b){clearBoard();int cells[7][2];
  for(int i=-1;i<9;i++)for(int j=-1;j<5;j++)for(int q=0;q<14;q++){int ok=1;
    for(int k=0;k<7;k++){int x=a+i*7+pat[q][k][0],y=b+j*14+pat[q][k][1];cells[k][0]=x;cells[k][1]=y;if(x<0||x>=N||y<0||y>=N){ok=0;break;}}
    if(!ok)continue;int id=findPlace(cells);if(id<0)continue;if(!fits(id))continue;putP(id,1);curIds[curN++]=id;}
  return curN;}
// greedy fill of whole board
static void greedyAll(){
  for(int y=0;y<N;y++)for(int x=0;x<N;x++){int c=y*N+x;if((occ[y]>>x)&1ULL)continue;
    int s=cstart[c],e=cstart[c+1];static int buf[160];int cnt=0;
    for(int i=s;i<e;i++){int id=clist[i];if(fits(id)){if(cnt<160)buf[cnt++]=id;}}
    if(!cnt)continue;int id=buf[rndi(cnt)];putP(id,1);curIds[curN++]=id;}}
// region repair structures
static int box_x0,box_x1,box_y0,box_y1,reg_x0,reg_x1,reg_y0,reg_y1;
static u64 dead[N],boxmaskRow;
static int stackIds[600];static int stackN=0;
static int bestAdd;static int bestIdsLoc[600];static int bestNLoc;
static long nodes,nodeLimit;
static void dfs(){
  if(++nodes>nodeLimit)return;
  int found=-1;
  for(int y=box_y0;y<=box_y1;y++){u64 fr=(~occ[y])&(~dead[y])&boxmaskRow;if(fr){found=y*N+ctz(fr);break;}}
  if(found<0){if(stackN>bestAdd){bestAdd=stackN;bestNLoc=stackN;memcpy(bestIdsLoc,stackIds,sizeof(int)*stackN);}return;}
  int s=cstart[found],e=cstart[found+1];static int buf[160];int cnt=0;
  for(int i=s;i<e;i++){int id=clist[i];if(fits(id)){if(cnt<160)buf[cnt++]=id;}}
  for(int i=cnt-1;i>0;i--){int j=rndi(i+1);int t=buf[i];buf[i]=buf[j];buf[j]=t;}
  for(int i=0;i<cnt;i++){int id=buf[i];putP(id,1);stackIds[stackN++]=id;dfs();stackN--;putP(id,0);if(nodes>nodeLimit)return;}
  int cy=found/N,cx=found%N;dead[cy]|=1ULL<<cx;dfs();dead[cy]&=~(1ULL<<cx);}
// greedy repair inside box
static int gAdd;static int gIds[600];static int gN;
static void greedyBox(){
  int n0=stackN;
  for(int y=box_y0;y<=box_y1;y++)for(int x=box_x0;x<=box_x1;x++){
    if(!(boxmaskRow>>x&1ULL))continue; if((occ[y]>>x)&1ULL)continue;
    int c=y*N+x;int s=cstart[c],e=cstart[c+1];static int buf[160];int cnt=0;
    for(int i=s;i<e;i++){int id=clist[i];if(fits(id)){if(cnt<160)buf[cnt++]=id;}}
    if(!cnt)continue;int id=buf[rndi(cnt)];putP(id,1);stackIds[stackN++]=id;}
}
int main(int argc,char**argv){
  double tlimit=argc>1?atof(argv[1]):30.0; unsigned int seed=argc>2?(unsigned)atoi(argv[2]):1;
  double temp0=argc>3?atof(argv[3]):1.0;
  rs=seed*2654435761u+1;
  genOrients();genPlacements();clock_t t0=clock();
  bestN=0;
  int bcnt=-1,ba=0,bb=0;
  for(int a=0;a<7;a++)for(int b=0;b<14;b++){int c=patternFill(a,b);if(c>bcnt){bcnt=c;ba=a;bb=b;}}
  patternFill(ba,bb);greedyAll();
  if(curN>bestN){bestN=curN;memcpy(bestIds,curIds,sizeof(int)*curN);saveBest("/work/solution.txt");}
  for(int it=0;it<200;it++){clearBoard();greedyAll();if(curN>bestN){bestN=curN;memcpy(bestIds,curIds,sizeof(int)*curN);saveBest("/work/solution.txt");}}
  patternFill(ba,bb);greedyAll();
  if(curN>bestN){bestN=curN;memcpy(bestIds,curIds,sizeof(int)*curN);saveBest("/work/solution.txt");}
  fprintf(stderr,"start=%d (%.2fs)\n",bestN,(double)(clock()-t0)/CLOCKS_PER_SEC);
  long iters=0,imp=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
    iters++;
    int mode=rndi(100);
    int w,h,cx,cy;
    if(mode<22){ w=N; h=3+rndi(7); cx=0; cy=rndi(N-h+1);}       // row band
    else if(mode<44){ h=N; w=3+rndi(7); cy=0; cx=rndi(N-w+1);}   // col band
    else if(mode<72){ // free-cell centred
      int tries=0,fx=-1,fy=-1;
      while(tries<60){int y=rndi(N),x=rndi(N);if(!((occ[y]>>x)&1ULL)){fx=x;fy=y;break;}tries++;}
      if(fx<0){fx=rndi(N);fy=rndi(N);}
      w=4+rndi(9);h=4+rndi(9);cx=fx-rndi(w);cy=fy-rndi(h);
    } else if(mode<92){ w=5+rndi(10);h=5+rndi(10);cx=rndi(N-w+1);cy=rndi(N-h+1);}
    else { w=12+rndi(16);h=12+rndi(16);if(w>N)w=N;if(h>N)h=N;cx=rndi(N-w+1);cy=rndi(N-h+1);}
    reg_x0=cx<0?0:cx; reg_y0=cy<0?0:cy; reg_x1=cx+w-1; if(reg_x1>N-1)reg_x1=N-1; reg_y1=cy+h-1; if(reg_y1>N-1)reg_y1=N-1;
    static int removed[600];int nrem=0;static int mark[MAXP];
    for(int y=reg_y0;y<=reg_y1;y++)for(int x=reg_x0;x<=reg_x1;x++){int id=placedAt[y*N+x];if(id>=0&&!mark[id]){mark[id]=1;removed[nrem++]=id;}}
    int oldCount=curN;
    for(int i=0;i<nrem;i++){putP(removed[i],0);mark[removed[i]]=0;}
    int nn=0;for(int i=0;i<curN;i++){int id=curIds[i];int isr=0;for(int j=0;j<nrem;j++)if(removed[j]==id){isr=1;break;}if(!isr)curIds[nn++]=id;}curN=nn;
    box_x0=reg_x0-3;if(box_x0<0)box_x0=0;box_y0=reg_y0-3;if(box_y0<0)box_y0=0;
    box_x1=reg_x1+3;if(box_x1>N-1)box_x1=N-1;box_y1=reg_y1+3;if(box_y1>N-1)box_y1=N-1;
    boxmaskRow=((box_x1-box_x0+1)>=64?~0ULL:((1ULL<<(box_x1-box_x0+1))-1))<<box_x0;
    memset(dead,0,sizeof(dead));stackN=0;bestAdd=-1;bestNLoc=0;nodes=0;
    long area=(long)(box_x1-box_x0+1)*(box_y1-box_y0+1);
    if(rndi(100)<60){
      nodeLimit=400+(long)nrem*(long)(30+rndi(600)); if(nodeLimit>200000)nodeLimit=200000;
      dfs();
      for(int i=0;i<bestNLoc;i++){putP(bestIdsLoc[i],1);curIds[curN++]=bestIdsLoc[i];}
    } else {
      // repeated randomized greedy
      bestNLoc=0;int bi=0;
      int K=8+rndi(30);
      static int tmpIds[600];
      for(int t=0;t<K;t++){
        stackN=0;greedyBox();
        if(stackN>bestNLoc){bestNLoc=stackN;memcpy(tmpIds,stackIds,sizeof(int)*stackN);}
        for(int i=stackN-1;i>=0;i--)putP(stackIds[i],0);
      }
      memcpy(bestIdsLoc,tmpIds,sizeof(int)*bestNLoc);for(int i=0;i<bestNLoc;i++){putP(tmpIds[i],1);curIds[curN++]=tmpIds[i];}
    }
    int newCount=curN;
    if(newCount>bestN){bestN=newCount;memcpy(bestIds,curIds,sizeof(int)*curN);saveBest("/work/solution.txt");imp++;}
    int acc=0;
    if(newCount>=oldCount)acc=1;
    else{ double T=temp0*(1.0-0.5*((double)(clock()-t0)/CLOCKS_PER_SEC)/tlimit); if(T<0.15)T=0.15;
      if(rndf()<exp((newCount-oldCount)/T))acc=1; }
    if(!acc){
      for(int i=0;i<bestNLoc;i++)putP(bestIdsLoc[i],0);
      // note: for greedy branch bestIdsLoc unused; we placed tmpIds. handle generally:
      curN=oldCount-nrem;
      for(int i=0;i<nrem;i++){putP(removed[i],1);curIds[curN++]=removed[i];}
    }
    if((iters%40000)==0){clearBoard();for(int i=0;i<bestN;i++){putP(bestIds[i],1);curIds[curN++]=bestIds[i];}}
  }
  fprintf(stderr,"iters=%ld imp=%ld best=%d time=%.1f\n",iters,imp,bestN,(double)(clock()-t0)/CLOCKS_PER_SEC);
  saveBest("/work/solution.txt");return 0;}
