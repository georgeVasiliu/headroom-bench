#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define MAXP 30000
typedef unsigned long long u64;
static inline int ctz(u64 x){return __builtin_ctzll(x);}
static unsigned int rs=2463534242u;
static inline unsigned int rnd(){ rs^=rs<<13; rs^=rs>>17; rs^=rs<<5; return rs;}
static inline int rndi(int n){ return (int)(rnd()%(unsigned)n); }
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
static void clearBoard(){memset(occ,0,sizeof(occ));for(int i=0;i<N*N;i++)placedAt[i]=-1;curN=0;}
static int patternFill(int a,int b){clearBoard();int cells[7][2];
  for(int i=-1;i<9;i++)for(int j=-1;j<5;j++)for(int q=0;q<14;q++){int ok=1;
    for(int k=0;k<7;k++){int x=a+i*7+pat[q][k][0],y=b+j*14+pat[q][k][1];cells[k][0]=x;cells[k][1]=y;if(x<0||x>=N||y<0||y>=N){ok=0;break;}}
    if(!ok)continue;int id=findPlace(cells);if(id<0)continue;if(!fits(id))continue;putP(id,1);curIds[curN++]=id;}
  return curN;}
static void greedyAll(){
  for(int y=0;y<N;y++)for(int x=0;x<N;x++){int c=y*N+x;if((occ[y]>>x)&1ULL)continue;
    int s=cstart[c],e=cstart[c+1];static int buf[160];int cnt=0;
    for(int i=s;i<e;i++){int id=clist[i];if(fits(id)){if(cnt<160)buf[cnt++]=id;}}
    if(!cnt)continue;int id=buf[rndi(cnt)];putP(id,1);curIds[curN++]=id;}}
int main(int argc,char**argv){
  double tlimit=argc>1?atof(argv[1]):30.0; unsigned int seed=argc>2?(unsigned)atoi(argv[2]):1;
  int maxConf=argc>3?atoi(argv[3]):3;
  rs=seed*2654435761u+1;
  genOrients();genPlacements();clock_t t0=clock();
  bestN=0;
  int bcnt=-1,ba=0,bb=0;
  for(int a=0;a<7;a++)for(int b=0;b<14;b++){int c=patternFill(a,b);if(c>bcnt){bcnt=c;ba=a;bb=b;}}
  patternFill(ba,bb);greedyAll();
  if(curN>bestN){bestN=curN;memcpy(bestIds,curIds,sizeof(int)*curN);saveBest("/work/solution.txt");}
  fprintf(stderr,"start=%d\n",bestN);
  long moves=0; long iters=0;
  int conflicts[16];
  static long tabu[MAXP];
  memset(tabu,0,sizeof(tabu));
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
    iters++;
    /* pick a free cell: sample */
    int c=-1;
    for(int t=0;t<120;t++){int y=rndi(N),x=rndi(N);if(!((occ[y]>>x)&1ULL)){c=y*N+x;break;}}
    if(c<0){ /* board full-ish: restart from best */
      clearBoard();for(int i=0;i<bestN;i++){putP(bestIds[i],1);curIds[curN++]=bestIds[i];}
      continue;
    }
    int s=cstart[c],e=cstart[c+1];
    int bestId=-1,bestConf=99;
    for(int i=s;i<e;i++){
      int id=clist[i];
      int nc=0;
      for(int k=0;k<7;k++){int o=placedAt[pl[id].cy[k]*N+pl[id].cx[k]];
        if(o>=0){int dup=0;for(int j=0;j<nc;j++)if(conflicts[j]==o){dup=1;break;}if(!dup&&nc<16)conflicts[nc++]=o;}}
      if(nc>maxConf)continue;
      int ok=1;for(int j=0;j<nc;j++)if(tabu[conflicts[j]]>iters){ok=0;break;}
      if(!ok)continue;
      if(nc<bestConf||(nc==bestConf&&rndi(2)==0)){bestConf=nc;bestId=id;}
    }
    if(bestId<0){ /* all blocked: temporarily allow worst */
      continue;
    }
    /* recompute conflict list for bestId */
    int nc=0;
    for(int k=0;k<7;k++){int o=placedAt[pl[bestId].cy[k]*N+pl[bestId].cx[k]];
      if(o>=0){int dup=0;for(int j=0;j<nc;j++)if(conflicts[j]==o){dup=1;break;}if(!dup)conflicts[nc++]=o;}}
    for(int j=0;j<nc;j++){putP(conflicts[j],0);}
    /* remove from curIds */
    int nn=0;for(int i=0;i<curN;i++){int id=curIds[i];int isr=0;for(int j=0;j<nc;j++)if(conflicts[j]==id){isr=1;break;}if(!isr)curIds[nn++]=id;}curN=nn;
    putP(bestId,1);curIds[curN++]=bestId;
    tabu[bestId]=iters+7+rndi(8);
    moves++;
    if(curN>bestN){bestN=curN;memcpy(bestIds,curIds,sizeof(int)*curN);saveBest("/work/solution.txt");
      fprintf(stderr,"imp %d at iter %ld (%.1fs)\n",bestN,iters,(double)(clock()-t0)/CLOCKS_PER_SEC);}
  }
  fprintf(stderr,"iters=%ld moves=%ld best=%d\n",iters,moves,bestN);
  saveBest("/work/solution.txt");return 0;}
