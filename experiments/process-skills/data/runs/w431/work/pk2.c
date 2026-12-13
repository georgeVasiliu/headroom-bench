#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static const int PX[7]={0,0,0,0,1,2,2}, PY[7]={0,1,2,3,1,0,1};
int sh[8][7][2]; int nsh=0;
int W,H,NC;
int *pl; int np;
int *cP[2500]; int cCnt[2500];
int avail[30000], cAv[2500];
char occ[2500];
int freeCnt;
int bestPlaced; int bestCells[400][7]; int nbest;
int stk[400][7]; int sp;
long nodes, nodeLimit;
unsigned long long rs=88172645463325252ULL;
static inline unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rnd(int n){return (int)(xr()%(unsigned long long)n);}
void normshape(int s[7][2],int out[7][2]){int mx=100,my=100;for(int i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}for(int i=0;i<7;i++){out[i][0]=s[i][0]-mx;out[i][1]=s[i][1]-my;}}
int isdup(int o[7][2]){int a[7],b[7],i,j;for(i=0;i<7;i++)a[i]=o[i][0]*10+o[i][1];
 for(int s=0;s<nsh;s++){for(i=0;i<7;i++)b[i]=sh[s][i][0]*10+sh[s][i][1];
  int ua[7],ub[7];memcpy(ua,a,sizeof a);memcpy(ub,b,sizeof b);
  for(i=0;i<7;i++)for(j=i+1;j<7;j++){if(ua[j]<ua[i]){int t=ua[i];ua[i]=ua[j];ua[j]=t;}if(ub[j]<ub[i]){int t=ub[i];ub[i]=ub[j];ub[j]=t;}}
  int e=1;for(i=0;i<7;i++)if(ua[i]!=ub[i])e=0; if(e)return 1;}
 return 0;}
void genshapes(){int cur[7][2],o[7][2],i;
 for(i=0;i<7;i++){cur[i][0]=PX[i];cur[i][1]=PY[i];}
 for(int r=0;r<4;r++){int t[7][2];for(i=0;i<7;i++){t[i][0]=cur[i][1];t[i][1]=-cur[i][0];}memcpy(cur,t,sizeof t);
  normshape(cur,o);if(!isdup(o)){memcpy(sh[nsh],o,sizeof o);nsh++;}
  int m[7][2];for(i=0;i<7;i++){m[i][0]=-cur[i][0];m[i][1]=cur[i][1];}normshape(m,o);if(!isdup(o)){memcpy(sh[nsh],o,sizeof o);nsh++;}}}
int ordP[30000];
void setup(){
  np=0; pl=malloc(sizeof(int)*7*30000);
  for(int i=0;i<NC;i++){cCnt[i]=0;cP[i]=malloc(sizeof(int)*600);}
  for(int s=0;s<nsh;s++){int mw=0,mh=0;for(int i=0;i<7;i++){if(sh[s][i][0]>mw)mw=sh[s][i][0];if(sh[s][i][1]>mh)mh=sh[s][i][1];}
   for(int ty=0;ty+mh<H;ty++)for(int tx=0;tx+mw<W;tx++){int*pp=pl+np*7;
    for(int i=0;i<7;i++)pp[i]=(ty+sh[s][i][1])*W+tx+sh[s][i][0];
    for(int i=0;i<7;i++)cP[pp[i]][cCnt[pp[i]]++]=np;
    np++;}}
  for(int i=0;i<np;i++){avail[i]=7;ordP[i]=i;}
  for(int i=0;i<NC;i++)cAv[i]=cCnt[i];
  memset(occ,0,NC); freeCnt=NC; sp=0; bestPlaced=-1; nbest=0;
}
void placeP(int pi){int*pp=pl+pi*7;
  for(int i=0;i<7;i++){int c=pp[i];occ[c]=1;freeCnt--;
    int *L=cP[c]; int n=cCnt[c];
    for(int k=0;k<n;k++){int q=L[k]; if(avail[q]==7){avail[q]=6;int*qq=pl+q*7;for(int j=0;j<7;j++)cAv[qq[j]]--;} else avail[q]--;}}
}
void unplaceP(int pi){int*pp=pl+pi*7;
  for(int i=0;i<7;i++){int c=pp[i];
    int *L=cP[c]; int n=cCnt[c];
    for(int k=0;k<n;k++){int q=L[k]; if(avail[q]==6){avail[q]=7;int*qq=pl+q*7;for(int j=0;j<7;j++)cAv[qq[j]]++;} else avail[q]++;}}
  for(int i=0;i<7;i++){occ[pp[i]]=0;freeCnt++;}}
void saveBest(const char*p){FILE*f=fopen(p,"w");for(int i=0;i<nbest;i++){for(int j=0;j<7;j++)fprintf(f,"%d %d%c",bestCells[i][j]%W,bestCells[i][j]/W,j==6?'\n':' ');}fclose(f);}
int holesLeft;
void dfs(int placed){
  if(++nodes>nodeLimit) return;
  if(placed + freeCnt/7 <= bestPlaced) return;
  // find uncovered cell with min cAv
  int bc=-1,bv=1<<30;
  for(int c=0;c<NC;c++) if(!occ[c] && cAv[c]<bv){bv=cAv[c];bc=c;if(bv<=1)break;}
  if(bc<0){ if(placed>bestPlaced){bestPlaced=placed;nbest=sp;memcpy(bestCells,stk,sizeof(int)*7*sp);} return; }
  if(bv==0){
    if(holesLeft>0){holesLeft--;occ[bc]=2;freeCnt--;dfs(placed);occ[bc]=0;freeCnt++;holesLeft++;}
    return;
  }
  int *L=cP[bc]; int n=cCnt[bc];
  int cand[600],nc=0;
  for(int k=0;k<n;k++){int q=L[k];if(avail[q]==7)cand[nc++]=q;}
  // shuffle
  for(int k=nc-1;k>0;k--){int j=rnd(k+1);int t=cand[k];cand[k]=cand[j];cand[j]=t;}
  for(int k=0;k<nc;k++){
    int q=cand[k]; placeP(q); memcpy(stk[sp],pl+q*7,sizeof(int)*7);sp++;
    dfs(placed+1);
    sp--; unplaceP(q);
    if(nodes>nodeLimit) return;
  }
  if(holesLeft>0){holesLeft--;occ[bc]=2;freeCnt--;dfs(placed);occ[bc]=0;freeCnt++;holesLeft++;}
}
int genTorus(int w,int h){
  W=w;H=h;NC=w*h;
  pl=malloc(sizeof(int)*7*30000);
  for(int i=0;i<NC;i++){cCnt[i]=0;cP[i]=malloc(sizeof(int)*600);}
  np=0;
  for(int s=0;s<nsh;s++)for(int ty=0;ty<h;ty++)for(int tx=0;tx<w;tx++){
    int cells[7]; int ok=1;
    for(int i=0;i<7;i++){int yy=((ty+sh[s][i][1])%h+h)%h, xx=((tx+sh[s][i][0])%w+w)%w; cells[i]=yy*w+xx;}
    for(int i=0;i<7&&ok;i++)for(int j=i+1;j<7;j++) if(cells[i]==cells[j]){ok=0;break;}
    if(!ok) continue;
    for(int i=0;i<7;i++)pl[np*7+i]=cells[i];
    for(int i=0;i<7;i++)cP[cells[i]][cCnt[cells[i]]++]=np;
    np++;
  }
  for(int i=0;i<np;i++){avail[i]=7;}
  for(int i=0;i<NC;i++)cAv[i]=cCnt[i];
  memset(occ,0,NC); freeCnt=NC; sp=0; bestPlaced=-1; nbest=0;
  return np;
}
int main(int argc,char**argv){
  genshapes();
  if(!strcmp(argv[1],"torus")){
    int w=atoi(argv[2]),h=atoi(argv[3]);
    genTorus(w,h);
    nodeLimit=atol(argv[4]); holesLeft=0; nodes=0;
    rs^=12345;
    dfs(0);
    printf("torus %dx%d np=%d cells=%d best=%d nodes=%ld %s\n",w,h,np,w*h,bestPlaced,nodes,(bestPlaced*7==w*h)?"TILABLE":"no");
    if(bestPlaced*7==w*h){FILE*f=fopen(argv[5],"w");for(int i=0;i<nbest;i++){for(int j=0;j<7;j++)fprintf(f,"%d %d%c",bestCells[i][j]%W,bestCells[i][j]/W,j==6?'\n':' ');}fclose(f);}
    return 0;
  }
  if(!strcmp(argv[1],"rect")){
    W=atoi(argv[2]);H=atoi(argv[3]);NC=W*H;
    long lim = argc>4?atol(argv[4]):2000000;
    setup(); nodeLimit=lim; holesLeft=0; nodes=0;
    dfs(0);
    printf("rect %dx%d cells=%d np=%d best=%d nodes=%ld %s\n",W,H,NC,np,bestPlaced,nodes,(bestPlaced*7==NC)?"TILABLE":"no");
    return 0;
  }
  if(!strcmp(argv[1],"board")){
    W=47;H=47;NC=47*47;
    double tl=atof(argv[2]); int holes=atoi(argv[3]);
    long lim = argc>4?atol(argv[4]):1000000000L;
    unsigned long long seed = argc>5?strtoull(argv[5],0,10):12345;
    rs^=seed*2654435761ULL;
    setup(); nodeLimit=lim; holesLeft=holes; nodes=0;
    clock_t t0=clock();
    dfs(0);
    printf("board holes=%d best=%d nodes=%ld time=%.2f\n",holes,bestPlaced,nodes,(double)(clock()-t0)/CLOCKS_PER_SEC);
    saveBest(argv[6]);
    return 0;
  }
  return 0;
}
