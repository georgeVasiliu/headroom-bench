#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 47
#define MAXP 400
#define MAXPL 20000
int W=N,H=N;
int PL[8][7][2], NO;
int npl=0;
int plx[MAXPL],ply[MAXPL],plo[MAXPL];
int plcell[MAXPL][7];
/* placements covering a cell */
int *cstart,*ccnt; int *cpl;
/* state */
int occp[N][N];       /* piece slot id or -1 */
int slotx[MAXP],sloty[MAXP],sloto[MAXP]; char slotused[MAXP];
int nunused=0;
int uncov[N*N]; int upos[N*N]; int nuncov=0;
int wt[N*N];
int bestn=-1;
int bsx[MAXP],bsy[MAXP],bso[MAXP]; char bsu[MAXP];
unsigned RNG;
static inline unsigned rnd(){ RNG^=RNG<<13; RNG^=RNG>>17; RNG^=RNG<<5; return RNG; }
void genOrient(){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  int seen[8][7][2]; NO=0;
  for(int r=0;r<4;r++){
    if(r>0) for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];cur[i][0]=y;cur[i][1]=-x;}
    for(int f=0;f<2;f++){
      int t[7][2];
      for(int i=0;i<7;i++){t[i][0]= f? -cur[i][0]:cur[i][0]; t[i][1]=cur[i][1];}
      int mx=100,my=100;
      for(int i=0;i<7;i++){if(t[i][0]<mx)mx=t[i][0]; if(t[i][1]<my)my=t[i][1];}
      for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
      int dup=0;
      for(int s=0;s<NO&&!dup;s++){int same=1;
        for(int i=0;i<7&&same;i++){int fnd=0;for(int j=0;j<7;j++) if(t[i][1]*8+t[i][0]==seen[s][j][1]*8+seen[s][j][0]) fnd=1; if(!fnd)same=0;}
        if(same)dup=1;}
      if(!dup){for(int i=0;i<7;i++){seen[NO][i][0]=t[i][0];seen[NO][i][1]=t[i][1];}NO++;}
    }
  }
  memcpy(PL,seen,sizeof(PL));
}
void buildPlacements(){
  genOrient();
  npl=0;
  for(int o=0;o<NO;o++){
    int mw=0,mh=0;
    for(int i=0;i<7;i++){if(PL[o][i][0]>mw)mw=PL[o][i][0]; if(PL[o][i][1]>mh)mh=PL[o][i][1];}
    for(int oy=0;oy+mh<H;oy++)for(int ox=0;ox+mw<W;ox++){
      plx[npl]=ox;ply[npl]=oy;plo[npl]=o;
      for(int i=0;i<7;i++) plcell[npl][i]=(oy+PL[o][i][1])*W+ox+PL[o][i][0];
      npl++;
    }
  }
  cstart=calloc(W*H+1,sizeof(int));
  ccnt=calloc(W*H,sizeof(int));
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++)ccnt[plcell[p][i]]++;
  int acc=0; for(int c=0;c<W*H;c++){cstart[c]=acc;acc+=ccnt[c];}
  cstart[W*H]=acc;
  cpl=malloc(sizeof(int)*acc);
  int *pos=malloc(sizeof(int)*W*H);
  for(int c=0;c<W*H;c++)pos[c]=cstart[c];
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++) cpl[pos[plcell[p][i]]++]=p;
  free(pos);
}
static inline void setuncov(int c){
  if(upos[c]<0){ upos[c]=nuncov; uncov[nuncov++]=c; }
}
static inline void clruncov(int c){
  if(upos[c]>=0){ int i=upos[c]; int last=uncov[--nuncov]; uncov[i]=last; upos[last]=i; upos[c]=-1; }
}
void clearState(){
  for(int y=0;y<H;y++)for(int x=0;x<W;x++)occp[y][x]=-1;
  for(int i=0;i<MAXP;i++)slotused[i]=0;
  nunused=0;
  nuncov=0;
  for(int c=0;c<W*H;c++){upos[c]=nuncov;uncov[nuncov++]=c;wt[c]=1;}
}
void removeSlot(int s){
  int x=slotx[s],y=sloty[s],o=sloto[s];
  for(int i=0;i<7;i++){int xx=x+PL[o][i][0],yy=y+PL[o][i][1]; occp[yy][xx]=-1; setuncov(yy*W+xx);}
  slotused[s]=0; nunused--;
}
int placeSlot(int x,int y,int o){
  int s=-1; for(int i=0;i<MAXP;i++) if(!slotused[i]){s=i;break;}
  if(s<0)return -1;
  slotused[s]=1;slotx[s]=x;sloty[s]=y;sloto[s]=o;nunused++;
  for(int i=0;i<7;i++){int xx=x+PL[o][i][0],yy=y+PL[o][i][1]; occp[yy][xx]=s; clruncov(yy*W+xx);}
  return s;
}
void writeslots(FILE*f){
  for(int i=0;i<MAXP;i++) if(slotused[i]){int o=sloto[i];for(int j=0;j<7;j++)fprintf(f,"%d %d ",slotx[i]+PL[o][j][0],sloty[i]+PL[o][j][1]);fprintf(f,"\n");}
}
void recordbest(const char*out){
  bestn=nunused;
  memcpy(bsx,slotx,sizeof(slotx));memcpy(bsy,sloty,sizeof(sloty));memcpy(bso,sloto,sizeof(sloto));memcpy(bsu,slotused,sizeof(slotused));
  FILE*f=fopen(out,"w"); writeslots(f); fclose(f);
}
int main(int argc,char**argv){
  unsigned seed=argc>1?(unsigned)atoi(argv[1]):1;
  double tlim=argc>2?atof(argv[2]):10.0;
  const char*out=argc>3?argv[3]:"/work/best_sol.txt";
  RNG=seed*2654435761u+1234567u;
  buildPlacements();
  fprintf(stderr,"npl=%d\n",npl);
  clearState();
  recordbest(out);
  clock_t t0=clock();
  long long iters=0;
  int lastimprove=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<tlim){
    iters++;
    if(nuncov==0) break;
    int c=uncov[rnd()%nuncov];
    /* evaluate placements covering c */
    int s=cstart[c],e=cstart[c]+ccnt[c];
    int bestcost=1<<30; int bestpl=-1; int ties=0;
    for(int k=s;k<e;k++){
      int p=cpl[k];
      int cost=0;
      for(int i=0;i<7;i++){int cell=plcell[p][i]; if(occp[cell/W][cell%W]>=0) cost+=wt[cell];}
      if(cost<bestcost){bestcost=cost;bestpl=p;ties=1;}
      else if(cost==bestcost){ ties++; if(rnd()%ties==0) bestpl=p; }
    }
    if(bestpl<0) continue;
    /* remove conflicting pieces */
    int conf[7]; int nc=0;
    for(int i=0;i<7;i++){int cell=plcell[bestpl][i]; int q=occp[cell/W][cell%W]; if(q>=0){int dup=0;for(int j=0;j<nc;j++)if(conf[j]==q)dup=1; if(!dup)conf[nc++]=q;}}
    for(int j=0;j<nc;j++) removeSlot(conf[j]);
    placeSlot(plx[bestpl],ply[bestpl],plo[bestpl]);
    /* breakout weighting on uncovered cells near c */
    wt[c]+=1;
    if(nunused>bestn){ recordbest(out); lastimprove=iters; fprintf(stderr,"improved %d at iter %lld\n",bestn,iters); }
    if(nunused>=315) break;
  }
  fprintf(stderr,"iters=%lld best=%d\n",iters,bestn);
  return 0;
}
