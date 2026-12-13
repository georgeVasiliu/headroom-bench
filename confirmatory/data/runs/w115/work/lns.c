#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define MAXN 3000
#define MAXPL 80000
static int W,H,N;
static int pl[MAXPL][7]; static int np=0;
static int *cellStart,*cellCnt;
static unsigned char occ[MAXN];
static int pieceId[MAXN];   /* which piece covers cell */
static int pieceCells[400][7]; static int nPieces=0;
static int bestCells[400][7]; static int bestCount=0;
static int regionMark[MAXN];
static int dfsBest,dfsPieces,freeReg;
static int dfsSol[300][7]; static int dfsBestSol[300][7];
static long long dfsNodes,dfsNodeCap;
static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static int dfsRec(int i){
  dfsNodes++;
  if(dfsNodes>dfsNodeCap) return 0;
  while(i<N && (!regionMark[i]||occ[i])) i++;
  if(dfsPieces + freeReg/7 <= dfsBest) return 0;
  if(i>=N){
    if(dfsPieces>dfsBest){ dfsBest=dfsPieces; for(int k=0;k<dfsBest;k++) for(int t=0;t<7;t++) dfsBestSol[k][t]=dfsSol[k][t]; }
    return 0;
  }
  int s=cellStart[i], e=s+cellCnt[i];
  int ord[80],m=0;
  for(int k=s;k<e;k++) ord[m++]=k;
  for(int k=m-1;k>0;k--){ int j=rnd()%(k+1); int t=ord[k];ord[k]=ord[j];ord[j]=t; }
  for(int k=0;k<m;k++){
    int *c=pl[ord[k]];
    if(occ[c[0]]||occ[c[1]]||occ[c[2]]||occ[c[3]]||occ[c[4]]||occ[c[5]]||occ[c[6]]) continue;
    for(int t=0;t<7;t++) occ[c[t]]=1;
    freeReg-=7; dfsPieces++;
    for(int t=0;t<7;t++) dfsSol[dfsPieces-1][t]=c[t];
    dfsRec(i+1);
    dfsPieces--; freeReg+=7;
    for(int t=0;t<7;t++) occ[c[t]]=0;
    if(dfsNodes>dfsNodeCap) return 0;
  }
  /* leave cell i uncovered (waste) */
  occ[i]=1; freeReg--;
  dfsRec(i+1);
  freeReg++; occ[i]=0;
  return 0;
}
static void placePiece(int id,int *c){ for(int t=0;t<7;t++){ pieceCells[id][t]=c[t]; occ[c[t]]=1; pieceId[c[t]]=id; } }
static void removePiece(int id){
  for(int t=0;t<7;t++){ occ[pieceCells[id][t]]=0; pieceId[pieceCells[id][t]]=-1; }
  nPieces--;
  if(id!=nPieces){ for(int t=0;t<7;t++){ pieceCells[id][t]=pieceCells[nPieces][t]; pieceId[pieceCells[id][t]]=id; } }
}
static void setup(){
  N=W*H;
  cellStart=malloc(sizeof(int)*(N+1)); cellCnt=calloc(N+1,sizeof(int));
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int shapes[8][7][2]; int ns=0; int cur[7][2];
  for(int t=0;t<7;t++){cur[t][0]=base[t][0];cur[t][1]=base[t][1];}
  for(int r=0;r<4;r++){
    int nx[7][2];
    for(int t=0;t<7;t++){nx[t][0]=cur[t][1];nx[t][1]=-cur[t][0];}
    for(int t=0;t<7;t++){cur[t][0]=nx[t][0];cur[t][1]=nx[t][1];}
    for(int f=0;f<2;f++){
      int s[7][2];
      for(int t=0;t<7;t++){ s[t][0]= f? -cur[t][0]:cur[t][0]; s[t][1]=cur[t][1]; }
      int mx=0,my=0; for(int t=0;t<7;t++){ if(s[t][0]<mx)mx=s[t][0]; if(s[t][1]<my)my=s[t][1]; }
      for(int t=0;t<7;t++){ s[t][0]-=mx; s[t][1]-=my; }
      int dup=0;
      for(int u=0;u<ns && !dup;u++){ int used[7]={0}; int ok=1;
        for(int t=0;t<7;t++){ int f2=0; for(int v=0;v<7;v++) if(!used[v]&&shapes[u][v][0]==s[t][0]&&shapes[u][v][1]==s[t][1]){used[v]=1;f2=1;break;} if(!f2){ok=0;break;} }
        if(ok) dup=1; }
      if(!dup){ for(int t=0;t<7;t++){shapes[ns][t][0]=s[t][0];shapes[ns][t][1]=s[t][1];} ns++; }
    }
  }
  np=0;
  for(int si=0;si<ns;si++)
    for(int oy=0;oy<H;oy++)for(int ox=0;ox<W;ox++){
      int idx[7]; int ok=1;
      for(int t=0;t<7;t++){ int x=ox+shapes[si][t][0], y=oy+shapes[si][t][1]; if(x<0||x>=W||y<0||y>=H){ok=0;break;} idx[t]=y*W+x; }
      if(!ok) continue;
      int mn=idx[0]; for(int t=1;t<7;t++) if(idx[t]<mn)mn=idx[t];
      for(int t=0;t<7;t++) pl[np][t]=idx[t];
      for(int t=0;t<7;t++) if(pl[np][t]==mn){ int tmp=pl[np][0]; pl[np][0]=mn; pl[np][t]=tmp; break; }
      cellCnt[mn]++; np++;
    }
  int acc=0;
  for(int i=0;i<N;i++){ cellStart[i]=acc; acc+=cellCnt[i]; }
  int *fill=malloc(sizeof(int)*N); for(int i=0;i<N;i++) fill[i]=cellStart[i];
  static int pl2[MAXPL][7];
  for(int p=0;p<np;p++){ int a=pl[p][0]; int q=fill[a]++; for(int t=0;t<7;t++) pl2[q][t]=pl[p][t]; }
  memcpy(pl,pl2,sizeof(int)*7*np);
}
static void greedy(){
  memset(occ,0,N); for(int i=0;i<N;i++) pieceId[i]=-1; nPieces=0;
  for(int i=0;i<N;i++){
    if(occ[i]) continue;
    int s=cellStart[i], e=s+cellCnt[i]; int m=e-s;
    int start=(int)(rnd()% (m>0?m:1));
    for(int kk=0;kk<m;kk++){
      int k=s+(start+kk)%m; int *c=pl[k];
      if(occ[c[0]]||occ[c[1]]||occ[c[2]]||occ[c[3]]||occ[c[4]]||occ[c[5]]||occ[c[6]]) continue;
      placePiece(nPieces,c); nPieces++; break;
    }
  }
}
int main(int argc,char**argv){
  W=atoi(argv[1]); H=atoi(argv[2]);
  long long iters=atoll(argv[3]);
  dfsNodeCap=atoll(argv[4]);
  int winW=atoi(argv[5]), winH=atoi(argv[6]);
  if(argc>7) rs=strtoull(argv[7],0,10);
  clock_t t0=clock();
  setup();
  if(argc>8){
    FILE*fi=fopen(argv[8],"r"); int v[14];
    nPieces=0;
    while(1){ int got=0; for(int t=0;t<14;t++){ if(fscanf(fi,"%d",&v[t])!=1){got=1;break;} }
      if(got) break;
      for(int t=0;t<7;t++){ pieceCells[nPieces][t]=v[2*t+1]*W+v[2*t]; }
      nPieces++; }
    fclose(fi); bestCount=nPieces; memcpy(bestCells,pieceCells,sizeof(int)*7*nPieces);
    printf("loaded %d\n",nPieces); fflush(stdout);
  } else {
  for(int r=0;r<60;r++){
    greedy();
    if(nPieces>bestCount){ bestCount=nPieces; memcpy(bestCells,pieceCells,sizeof(int)*7*nPieces); }
  }
  }
  memcpy(pieceCells,bestCells,sizeof(int)*7*bestCount); nPieces=bestCount;
  memset(occ,0,N); for(int i=0;i<N;i++) pieceId[i]=-1;
  for(int k=0;k<nPieces;k++) for(int t=0;t<7;t++){ occ[pieceCells[k][t]]=1; pieceId[pieceCells[k][t]]=k; }
  printf("greedy %d\n",nPieces); fflush(stdout);
  static int hit[500]; static int keep[500][7]; static int rem[500];
  static int oldArr[500][7];
  for(long long it=0; it<iters; it++){
    int wx,wy; int mode=(int)(rnd()%3);
    if(mode==0){ int nU=0; static int unc[3000];
      for(int c=0;c<N;c++) if(!occ[c]) unc[nU++]=c;
      if(nU>0){ int c=unc[rnd()%nU]; wx=c%W-winW/2; wy=c/W-winH/2; }
      else { wx=(int)(rnd()%(W-winW+1)); wy=(int)(rnd()%(H-winH+1)); } }
    else if(mode==1){ wx=(int)(rnd()%(W-winW+1)); wy=(int)(rnd()%(H-winH+1)); }
    else { wx=(int)(rnd()%(W))-winW/2; wy=(int)(rnd()%(H))-winH/2; }
    int x0=wx, x1=wx+winW, y0=wy, y1=wy+winH;
    memset(regionMark,0,sizeof(int)*N);
    memset(hit,0,sizeof(hit));
    int nrem=0;
    for(int y=y0;y<y1;y++) for(int x=x0;x<x1;x++){
      if(x<0||x>=W||y<0||y>=H) continue;
      int c=y*W+x; regionMark[c]=1;
      int id=pieceId[c];
      if(id>=0 && !hit[id]){ hit[id]=1; rem[nrem++]=id; }
    }
    if(nrem==0) continue;
    for(int k=0;k<nrem;k++) for(int t=0;t<7;t++) oldArr[k][t]=pieceCells[rem[k]][t];
    /* compact surviving pieces */
    int nk=0;
    for(int k=0;k<nPieces;k++) if(!hit[k]){ for(int t=0;t<7;t++) keep[nk][t]=pieceCells[k][t]; nk++; }
    nPieces=nk; for(int k=0;k<nk;k++) for(int t=0;t<7;t++) pieceCells[k][t]=keep[k][t];
    memset(occ,0,N); for(int i=0;i<N;i++) pieceId[i]=-1;
    for(int k=0;k<nPieces;k++) for(int t=0;t<7;t++){ occ[pieceCells[k][t]]=1; pieceId[pieceCells[k][t]]=k; }
    for(int k=0;k<nrem;k++) for(int t=0;t<7;t++) regionMark[oldArr[k][t]]=1;
    int regSize=0; for(int c=0;c<N;c++) if(regionMark[c]) regSize++;
    freeReg=regSize; dfsPieces=0; dfsBest=nrem-1; dfsNodes=0;
    dfsRec(0);
    if(dfsBest>nrem || (dfsBest==nrem && (rnd()%4==0))){
      for(int k=0;k<dfsBest;k++){ placePiece(nPieces,dfsBestSol[k]); nPieces++; }
      if(nPieces>bestCount){ bestCount=nPieces; memcpy(bestCells,pieceCells,sizeof(int)*7*nPieces);
        printf("it=%lld best=%d t=%.1f\n",it,bestCount,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout);
        FILE*ff=fopen("best.txt","w");
        for(int k=0;k<bestCount;k++){ for(int t=0;t<7;t++) fprintf(ff,"%d %d%s",bestCells[k][t]%W,bestCells[k][t]/W,t<6?" ":"\n"); }
        fclose(ff); }
    } else {
      for(int k=0;k<nrem;k++){ placePiece(nPieces,oldArr[k]); nPieces++; }
    }
  }
  printf("FINAL %d time=%.1f\n",bestCount,(double)(clock()-t0)/CLOCKS_PER_SEC);
  FILE*f=fopen("best.txt","w");
  for(int k=0;k<bestCount;k++){ for(int t=0;t<7;t++) fprintf(f,"%d %d%s",bestCells[k][t]%W,bestCells[k][t]/W,t<6?" ":"\n"); }
  fclose(f);
  return 0;
}
