#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define W 47
#define H 47
#define NC (W*H)
#define MAXPL 40000
#define MAXR 2048
#define MAXLP 30000
typedef struct{int c[7];}Pl;
static Pl gpl[MAXPL]; static int ngpl;
static int glistStart[NC+1]; static int *glistData;
static int shp[8][7][2]; static int nsh;

static int occ[NC];
static int npieces; static int pc[400][7]; static int remP[400][7]; static int nrem;
static int bestn=-1;

static unsigned long long rs;
static unsigned rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32); }

/* region problem */
static int inR[NC]; static int Rcell[MAXR]; static int nR;
static Pl lpl[MAXLP]; static int nlpl;
static int lstart[MAXR+1]; static int *ldata;
static int lcnt[MAXLP]; static int lavail[MAXR]; static char locc[MAXR];
static int solPl[MAXLP]; static int nsolPl;
static int tgtHoles;
static long long nodes, nodeCap;
static int timedOut;
static clock_t tstart; static double tlimit;
static int found;
static int forcedFail;

static void lcover(int p){
  for(int k=0;k<7;k++){int c=lpl[p].c[k];locc[c]=1;
    for(int i=lstart[c];i<lstart[c+1];i++){int q=ldata[i];if(++lcnt[q]==1){for(int j=0;j<7;j++)lavail[lpl[q].c[j]]--;}}}
}
static void luncover(int p){
  for(int k=0;k<7;k++){int c=lpl[p].c[k];locc[c]=0;
    for(int i=lstart[c];i<lstart[c+1];i++){int q=ldata[i];if(--lcnt[q]==0){for(int j=0;j<7;j++)lavail[lpl[q].c[j]]++;}}}
}
static void lcovercell(int c){
  locc[c]=1;
  for(int i=lstart[c];i<lstart[c+1];i++){int q=ldata[i];if(++lcnt[q]==1){for(int j=0;j<7;j++)lavail[lpl[q].c[j]]--;}}
}
static void luncovecell(int c){
  locc[c]=0;
  for(int i=lstart[c];i<lstart[c+1];i++){int q=ldata[i];if(--lcnt[q]==0){for(int j=0;j<7;j++)lavail[lpl[q].c[j]]++;}}
}
static void lsearch(int holesLeft){
  if(found||forcedFail) return;
  if(++nodes>nodeCap){timedOut=1;return;}
  int freecnt=0,bestv=1<<30,pick=-1;
  for(int c=0;c<nR;c++) if(!locc[c]){freecnt++; if(lavail[c]<bestv)bestv=lavail[c];}
  if(freecnt==0){found=1;return;}
  if(freecnt%7>holesLeft) return;
  if(bestv==0){
    if(holesLeft==0) return;
    /* pick any zero-avail cell */
    for(int c=0;c<nR;c++) if(!locc[c]&&lavail[c]==0){pick=c;break;}
    lcovercell(pick); lsearch(holesLeft-1); if(found) {solPl[nsolPl++]=-1-pick;} else luncovecell(pick);
    return;
  }
  {int ncand=0;
   for(int c=0;c<nR;c++) if(!locc[c]&&lavail[c]==bestv){ncand++; if(rnd()%(unsigned)ncand==0)pick=c;}}
  int cands[300],ncd=0;
  for(int i=lstart[pick];i<lstart[pick+1];i++){int q=ldata[i];if(lcnt[q]==0&&ncd<300)cands[ncd++]=q;}
  for(int i=ncd-1;i>0;i--){int j=rnd()%(unsigned)(i+1);int t=cands[i];cands[i]=cands[j];cands[j]=t;}
  for(int i=0;i<ncd;i++){
    int q=cands[i]; lcover(q); lsearch(holesLeft);
    if(found){solPl[nsolPl++]=q;return;}
    luncover(q);
    if(timedOut||forcedFail) return;
  }
  if(holesLeft>0){ lcovercell(pick); lsearch(holesLeft-1); if(found){solPl[nsolPl++]=-1-pick;return;} luncovecell(pick); }
}
static void writeSol(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<npieces;i++){for(int k=0;k<7;k++){int c=pc[i][k];fprintf(f,"%d %d ",c%W,c/W);}fprintf(f,"\n");}
  fclose(f);
}
int main(int argc,char**argv){
  const char*init=argv[1]; double tlim=atof(argv[2]); rs=strtoull(argv[3],0,10);
  int winlo=atoi(argv[4]),winhi=atoi(argv[5]); nodeCap=atoll(argv[6]);
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  nsh=0;
  int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}
  for(int r=0;r<4;r++){
    for(int m=0;m<2;m++){
      int t[7][2];
      for(int i=0;i<7;i++){int a=cur[i][0],b=cur[i][1];if(m)a=-a;t[i][0]=a;t[i][1]=b;}
      int mnx=99,mny=99;for(int i=0;i<7;i++){if(t[i][0]<mnx)mnx=t[i][0];if(t[i][1]<mny)mny=t[i][1];}
      int dup=0;
      for(int j=0;j<nsh;j++){int eq=1;for(int i=0;i<7;i++){int a=t[i][0]-mnx,b=t[i][1]-mny;int f=0;for(int k=0;k<7;k++)if(shp[j][k][0]==a&&shp[j][k][1]==b){f=1;break;}if(!f){eq=0;break;}}if(eq){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){shp[nsh][i][0]=t[i][0]-mnx;shp[nsh][i][1]=t[i][1]-mny;}nsh++;}
    }
    int n2[7][2];for(int i=0;i<7;i++){n2[i][0]=cur[i][1];n2[i][1]=-cur[i][0];}
    memcpy(cur,n2,sizeof(n2));
  }
  ngpl=0;
  for(int s=0;s<nsh;s++){
    int mx=0,my=0;for(int i=0;i<7;i++){if(shp[s][i][0]>mx)mx=shp[s][i][0];if(shp[s][i][1]>my)my=shp[s][i][1];}
    for(int y=0;y+my<H;y++)for(int x=0;x+mx<W;x++){
      for(int i=0;i<7;i++)gpl[ngpl].c[i]=(y+shp[s][i][1])*W+(x+shp[s][i][0]);
      ngpl++;
    }
  }
  glistData=malloc(sizeof(int)*7*ngpl+16);
  for(int c=0;c<=NC;c++)glistStart[c]=0;
  for(int p=0;p<ngpl;p++)for(int k=0;k<7;k++)glistStart[gpl[p].c[k]+1]++;
  for(int c=0;c<NC;c++)glistStart[c+1]+=glistStart[c];
  {int*pos=malloc(sizeof(int)*(NC+1));memcpy(pos,glistStart,sizeof(int)*(NC+1));
   for(int p=0;p<ngpl;p++)for(int k=0;k<7;k++)glistData[pos[gpl[p].c[k]]++]=p;free(pos);}
  ldata=malloc(sizeof(int)*7*MAXLP+16);
  /* load init */
  memset(occ,0,sizeof(occ)); npieces=0;
  {FILE*f=fopen(init,"r"); int v[14];
   while(fscanf(f,"%d %d %d %d %d %d %d %d %d %d %d %d %d %d",&v[0],&v[1],&v[2],&v[3],&v[4],&v[5],&v[6],&v[7],&v[8],&v[9],&v[10],&v[11],&v[12],&v[13])==14){
     for(int k=0;k<7;k++){int c=v[2*k+1]*W+v[2*k];pc[npieces][k]=c;occ[c]=1;}
     npieces++;
   }
   fclose(f);}
  fprintf(stderr,"init pieces %d\n",npieces);
  bestn=npieces; writeSol("best.txt");
  tstart=clock();
  long long iters=0;
  while(1){
    if((iters&63)==0 && (double)(clock()-tstart)/CLOCKS_PER_SEC>tlim) break;
    iters++;
    /* choose window */
    int ws=winlo+rnd()%(unsigned)(winhi-winlo+1);
    int x0,y0;
    { int ux=-1,uy=-1,cnt0=0;
      for(int c=0;c<NC;c++) if(!occ[c]){cnt0++; if(rnd()%(unsigned)cnt0==0){ux=c%W;uy=c/W;}}
      if(ux<0){x0=0;y0=0;} else {
        int lo=ux-ws+1; if(lo<0)lo=0; if(lo>W-ws)lo=W-ws;
        x0=lo+(int)(rnd()%(unsigned)(ux-lo+1)); if(x0>W-ws)x0=W-ws; if(x0<0)x0=0;
        int lo2=uy-ws+1; if(lo2<0)lo2=0; if(lo2>H-ws)lo2=H-ws;
        y0=lo2+(int)(rnd()%(unsigned)(uy-lo2+1)); if(y0>H-ws)y0=H-ws; if(y0<0)y0=0;
      }
    }
    /* remove pieces intersecting window, collect freed cells */
    nR=0; nrem=0;
    int kept=0; int removed=0;
    static int keepFlag[400];
    for(int i=0;i<npieces;i++){
      int hit=0;
      for(int k=0;k<7;k++){int c=pc[i][k];int x=c%W,y=c/W;if(x>=x0&&x<x0+ws&&y>=y0&&y<y0+ws){hit=1;break;}}
      if(hit){removed++;keepFlag[i]=0;for(int k=0;k<7;k++){int c=pc[i][k];remP[nrem][k]=c;occ[c]=0;}nrem++;}
      else keepFlag[i]=1;
    }
    if(removed==0) continue;
    /* R = free cells within window bbox extended, plus freed cells (already free) */
    for(int y=y0;y<y0+ws;y++)for(int x=x0;x<x0+ws;x++){int c=y*W+x;if(!occ[c]){inR[c]=1;}}
    for(int i=0;i<npieces;i++) if(!keepFlag[i]) for(int k=0;k<7;k++) inR[pc[i][k]]=1;
    for(int c=0;c<NC;c++) if(inR[c]) Rcell[nR++]=c;
    /* compact kept pieces */
    {int j=0;for(int i=0;i<npieces;i++) if(keepFlag[i]){memcpy(pc[j],pc[i],sizeof(pc[i]));j++;} npieces=j;}
    /* build local problem */
    int mnx=W,mny=H,mxx=-1,mxy=-1;
    for(int i=0;i<nR;i++){int x=Rcell[i]%W,y=Rcell[i]/W;if(x<mnx)mnx=x;if(x>mxx)mxx=x;if(y<mny)mny=y;if(y>mxy)mxy=y;}
    int loc[NC]; for(int i=0;i<nR;i++) loc[Rcell[i]]=i;
    nlpl=0;
    for(int s=0;s<nsh;s++){
      int mx=0,my=0;for(int i=0;i<7;i++){if(shp[s][i][0]>mx)mx=shp[s][i][0];if(shp[s][i][1]>my)my=shp[s][i][1];}
      for(int y=mny;y+my<=mxy;y++)for(int x=mnx;x+mx<=mxx;x++){
        int ok=1;
        for(int i=0;i<7;i++){int c=(y+shp[s][i][1])*W+(x+shp[s][i][0]);if(!inR[c]){ok=0;break;}}
        if(!ok)continue;
        for(int i=0;i<7;i++)lpl[nlpl].c[i]=loc[(y+shp[s][i][1])*W+(x+shp[s][i][0])];
        nlpl++;
      }
    }
    for(int i=0;i<nR;i++) inR[Rcell[i]]=0;
    for(int c=0;c<=nR;c++)lstart[c]=0;
    for(int p=0;p<nlpl;p++)for(int k=0;k<7;k++)lstart[lpl[p].c[k]+1]++;
    for(int c=0;c<nR;c++)lstart[c+1]+=lstart[c];
    {int*pos=malloc(sizeof(int)*(nR+1));memcpy(pos,lstart,sizeof(int)*(nR+1));
     for(int p=0;p<nlpl;p++)for(int k=0;k<7;k++)ldata[pos[lpl[p].c[k]]++]=p;free(pos);}
    for(int c=0;c<nR;c++)lavail[c]=lstart[c+1]-lstart[c];
    memset(lcnt,0,sizeof(int)*nlpl);
    memset(locc,0,sizeof(char)*nR);
    int base=nR%7; int got=-1;
    nodes=0;timedOut=0;found=0;nsolPl=0;
    lsearch(base);
    if(found) got=base;
    if(found){
      int newp=(nR-got)/7;
      if(newp>=nrem){
        for(int i=nsolPl-1;i>=0;i--){
          if(solPl[i]<0) continue;
          int p=solPl[i];
          for(int k=0;k<7;k++){int c=Rcell[lpl[p].c[k]];pc[npieces][k]=c;occ[c]=1;}
          npieces++;
        }
        if(npieces>bestn){bestn=npieces;writeSol("best.txt");fprintf(stderr,"iters %lld best %d\n",iters,bestn);}
        continue;
      }
    }
    /* revert */
    for(int i=0;i<nrem;i++){for(int k=0;k<7;k++){int c=remP[i][k];occ[c]=1;pc[npieces][k]=c;}npieces++;}
  }
  fprintf(stderr,"final best %d iters %lld\n",bestn,iters);
  printf("%d\n",bestn);
  return 0;
}
