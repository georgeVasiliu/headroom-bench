#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define N 47
#define NC (N*N)
#define MAXPL 20000
#define MAXREG 900
#define MAXSLOT 400
#define MAXCAND 9000
#define NNMAX 70000

static const int PX[7]={0,0,0,0,1,2,2};
static const int PY[7]={0,1,2,3,1,0,1};

int ORI[8][7][2]; int nOr=0;
int ORIoff[8], ORIw[8], ORIh[8];
int PLcell[MAXPL][7]; int NP=0;
int csStart[NC+1]; int csList[MAXPL*7];

int cellPiece[NC];
int slotPl[MAXSLOT]; int nslots=0;
int slotStamp[MAXSLOT]; int stampCnt=0;
int plStamp[MAXPL]; int plStampVal=0;

int regCell[MAXREG]; int nreg;
int regStamp[NC]; int regStampCnt=0;
int regLocal[NC];
int candC[7][MAXCAND]; int candN; int candPl[MAXCAND];

int L_[NNMAX],R_[NNMAX],U_[NNMAX],D_[NNMAX],COL_[NNMAX],ROWO_[NNMAX],S_[MAXREG];
int colsLeft;
int bestCnt,curCnt;
int curSol[MAXSLOT],bestSol[MAXSLOT];
long long nodes,nodeLim;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndInt(int n){ return (int)(rnd()%(unsigned)n); }

static inline void coverC(int c){
  int h=c+1;
  R_[L_[h]]=R_[h]; L_[R_[h]]=L_[h]; colsLeft--;
  for(int i=D_[h];i!=h;i=D_[i])
    for(int j=R_[i];j!=i;j=R_[j]){ U_[D_[j]]=U_[j]; D_[U_[j]]=D_[j]; S_[COL_[j]]--; }
}
static inline void uncoverC(int c){
  int h=c+1;
  for(int i=U_[h];i!=h;i=U_[i])
    for(int j=L_[i];j!=i;j=L_[j]){ S_[COL_[j]]++; U_[D_[j]]=j; D_[U_[j]]=j; }
  R_[L_[h]]=h; L_[R_[h]]=h; colsLeft++;
}

void dfs(void){
  if(++nodes>nodeLim) return;
  if(R_[0]==0){ if(curCnt>bestCnt){bestCnt=curCnt;memcpy(bestSol,curSol,sizeof(int)*curCnt);} return; }
  if(curCnt + colsLeft/7 <= bestCnt) return;
  int bc=-1,bs=1<<30;
  for(int h=R_[0];h;h=R_[h]){ int c=h-1; if(S_[c]<bs){bs=S_[c];bc=c;if(bs<=1)break;} }
  coverC(bc);
  int h=bc+1;
  for(int i=D_[h];i!=h;){
    int nxt=D_[i];
    curSol[curCnt++]=ROWO_[i];
    for(int j=R_[i];j!=i;j=R_[j]) coverC(COL_[j]);
    dfs();
    for(int j=L_[i];j!=i;j=L_[j]) uncoverC(COL_[j]);
    curCnt--;
    if(nodes>nodeLim) break;
    i=nxt;
  }
  if(nodes<=nodeLim) dfs();   /* discard: leave cell bc empty */
  uncoverC(bc);
}

int main(int argc,char**argv){
  unsigned long long seed = argc>1?strtoull(argv[1],0,10):1;
  long long iters = argc>2?atoll(argv[2]):100000;
  nodeLim = argc>3?atoll(argv[3]):5000;
  const char*out=argc>4?argv[4]:"best.txt";
  int winMin = argc>5?atoi(argv[5]):6;
  int winMax = argc>6?atoi(argv[6]):16;
  int allowEq = argc>7?atoi(argv[7]):0;
  rs = seed*6364136223846793005ULL+1442695040888963407ULL; if(!rs)rs=12345;
  for(int i=0;i<30;i++) rnd();

  int cur[7][2]; for(int i=0;i<7;i++){cur[i][0]=PX[i];cur[i][1]=PY[i];}
  for(int t=0;t<4;t++){
    for(int s=0;s<2;s++){
      int tmp[7][2]; for(int i=0;i<7;i++){tmp[i][0]=s?-cur[i][0]:cur[i][0];tmp[i][1]=cur[i][1];}
      int mx=99,my=99; for(int i=0;i<7;i++){if(tmp[i][0]<mx)mx=tmp[i][0];if(tmp[i][1]<my)my=tmp[i][1];}
      for(int i=0;i<7;i++){tmp[i][0]-=mx;tmp[i][1]-=my;}
      int dup=0;
      for(int k=0;k<nOr&&!dup;k++){int same=1;for(int a=0;a<7&&same;a++){int f=0;for(int b=0;b<7;b++)if(ORI[k][b][0]==tmp[a][0]&&ORI[k][b][1]==tmp[a][1]){f=1;break;}if(!f)same=0;}if(same)dup=1;}
      if(!dup){for(int i=0;i<7;i++){ORI[nOr][i][0]=tmp[i][0];ORI[nOr][i][1]=tmp[i][1];}nOr++;}
    }
    int rot[7][2]; for(int i=0;i<7;i++){rot[i][0]=cur[i][1];rot[i][1]=-cur[i][0];}
    int mx=99,my=99; for(int i=0;i<7;i++){if(rot[i][0]<mx)mx=rot[i][0];if(rot[i][1]<my)my=rot[i][1];}
    for(int i=0;i<7;i++){rot[i][0]-=mx;rot[i][1]-=my;}
    memcpy(cur,rot,sizeof(rot));
  }
  for(int o=0;o<nOr;o++){
    int w=0,h=0; for(int i=0;i<7;i++){if(ORI[o][i][0]>w)w=ORI[o][i][0];if(ORI[o][i][1]>h)h=ORI[o][i][1];}
    ORIoff[o]=NP; ORIw[o]=w; ORIh[o]=h;
    for(int ty=0;ty+h<N;ty++)for(int tx=0;tx+w<N;tx++){
      if(NP>=MAXPL){fprintf(stderr,"too many placements\n");return 1;}
      for(int i=0;i<7;i++){int x=tx+ORI[o][i][0],y=ty+ORI[o][i][1];PLcell[NP][i]=y*N+x;}
      NP++;
    }
  }
  memset(csStart,0,sizeof(csStart));
  for(int p=0;p<NP;p++)for(int i=0;i<7;i++) csStart[PLcell[p][i]+1]++;
  for(int c=0;c<NC;c++) csStart[c+1]+=csStart[c];
  {int *fill=malloc(sizeof(int)*NC); memcpy(fill,csStart,sizeof(int)*NC);
   for(int p=0;p<NP;p++)for(int i=0;i<7;i++){int c=PLcell[p][i];csList[fill[c]++]=p;}
   free(fill);}
  fprintf(stderr,"NP=%d\n",NP);
  memset(cellPiece,-1,sizeof(cellPiece));

  /* greedy init with contact heuristic */
  if(argc<=8)
  for(int y=0;y<N;y++)for(int x=0;x<N;x++){
    int c=y*N+x;
    if(cellPiece[c]!=-1) continue;
    int bestp=-1,bestsc=-1;
    int k0=csStart[c],k1=csStart[c+1];
    for(int k=k0;k<k1;k++){
      int p=csList[k]; int ok=1;
      for(int i=0;i<7;i++) if(cellPiece[PLcell[p][i]]!=-1){ok=0;break;}
      if(!ok) continue;
      int sc=0;
      for(int i=0;i<7;i++){
        int cc=PLcell[p][i]; int cx=cc%N, cy=cc/N;
        if(cx==0||cx==N-1)sc++;
        if(cy==0||cy==N-1)sc++;
        int nb[4]={cx>0?cc-1:-1,cx<N-1?cc+1:-1,cy>0?cc-N:-1,cy<N-1?cc+N:-1};
        for(int q=0;q<4;q++) if(nb[q]>=0 && cellPiece[nb[q]]>=0) sc++;
      }
      sc = sc*16 + rndInt(16);
      if(sc>bestsc){bestsc=sc;bestp=p;}
    }
    if(bestp<0) continue;
    slotPl[nslots]=bestp;
    for(int i=0;i<7;i++) cellPiece[PLcell[bestp][i]]=nslots;
    nslots++;
  }
  if(argc>8){
    FILE*f=fopen(argv[8],"r");
    if(f){
      char line[4096];
      int cnt=0;
      while(fgets(line,sizeof(line),f)){
        int v[14]; int k=0; char*p=line;
        while(k<14){ while(*p==' '||*p=='\t'||*p=='\n')p++; if(!*p)break; v[k++]=atoi(p); while(*p&&*p!=' '&&*p!='\t'&&*p!='\n')p++; }
        if(k<14) continue;
        int mnx=99,mny=99;
        for(int i=0;i<7;i++){ if(v[2*i]<mnx)mnx=v[2*i]; if(v[2*i+1]<mny)mny=v[2*i+1]; }
        int sh[7][2]; for(int i=0;i<7;i++){sh[i][0]=v[2*i]-mnx;sh[i][1]=v[2*i+1]-mny;}
        int found=-1;
        for(int o=0;o<nOr&&found<0;o++){
          int same=1;
          for(int a=0;a<7&&same;a++){int ff=0;for(int b=0;b<7;b++)if(ORI[o][b][0]==sh[a][0]&&ORI[o][b][1]==sh[a][1]){ff=1;break;}if(!ff)same=0;}
          if(same) found=o;
        }
        if(found<0){fprintf(stderr,"bad line\n");continue;}
        int w=ORIw[found];
        int pid=ORIoff[found]+mny*(N-w)+mnx;
        slotPl[nslots]=pid;
        for(int i=0;i<7;i++) cellPiece[PLcell[pid][i]]=nslots;
        nslots++; cnt++;
      }
      fclose(f);
      fprintf(stderr,"loaded %d pieces\n",cnt);
    }
  }
  fprintf(stderr,"init pieces=%d\n",nslots);
  int bestTotal=nslots;
  {FILE*f=fopen(out,"w");
   for(int s=0;s<nslots;s++){int p=slotPl[s];for(int k=0;k<7;k++){int c=PLcell[p][k];fprintf(f,"%d %d%c",c%N,c/N,k==6?'\n':' ');}}
   fclose(f);}

  int *removed=malloc(sizeof(int)*MAXSLOT);
  int *slotMap=malloc(sizeof(int)*MAXSLOT);
  int *used=malloc(sizeof(int)*MAXSLOT);
  for(long long it=0;it<iters;it++){
    int w=winMin+rndInt(winMax-winMin+1), h=winMin+rndInt(winMax-winMin+1);
    int x0,y0;
    if((rnd()%100)<70){
      int c=-1;
      for(int t=0;t<40;t++){ int cc=rndInt(NC); if(cellPiece[cc]<0){c=cc;break;} }
      if(c<0) c=rndInt(NC);
      int cx=c%N, cy=c/N;
      x0=cx-rndInt(w); if(x0<0)x0=0; if(x0>N-w)x0=N-w;
      y0=cy-rndInt(h); if(y0<0)y0=0; if(y0>N-h)y0=N-h;
    } else { x0=rndInt(N-w+1); y0=rndInt(N-h+1); }
    stampCnt++;
    int nrem=0;
    for(int y=y0;y<y0+h;y++)for(int x=x0;x<x0+w;x++){
      int c=y*N+x; int s=cellPiece[c];
      if(s>=0 && slotStamp[s]!=stampCnt){ slotStamp[s]=stampCnt; removed[nrem++]=s; }
    }
    if(nrem==0) continue;
    regStampCnt++; nreg=0;
    for(int y=y0;y<y0+h;y++)for(int x=x0;x<x0+w;x++){
      int c=y*N+x; if(regStamp[c]!=regStampCnt){regStamp[c]=regStampCnt;regLocal[c]=nreg;regCell[nreg++]=c;}
    }
    for(int i=0;i<nrem;i++){
      int p=slotPl[removed[i]];
      for(int k=0;k<7;k++){int c=PLcell[p][k]; if(regStamp[c]!=regStampCnt){regStamp[c]=regStampCnt;regLocal[c]=nreg;regCell[nreg++]=c;}}
    }
    if(nreg>MAXREG-1) continue;
    /* candidates */
    candN=0; plStampVal++;
    int overflow=0;
    for(int ci=0;ci<nreg && !overflow;ci++){
      int c=regCell[ci];
      for(int k=csStart[c];k<csStart[c+1];k++){
        int p=csList[k];
        if(plStamp[p]==plStampVal) continue;
        plStamp[p]=plStampVal;
        int ok=1;
        for(int i=0;i<7;i++){int cc=PLcell[p][i]; if(regStamp[cc]!=regStampCnt){ok=0;break;}}
        if(!ok) continue;
        if(candN>=MAXCAND){overflow=1;break;}
        for(int i=0;i<7;i++) candC[i][candN]=regLocal[PLcell[p][i]];
        candPl[candN]=p; candN++;
      }
    }
    if(overflow) continue;
    /* build DLX: columns 1..nreg, root 0 */
    for(int c=0;c<nreg;c++){int h=c+1;COL_[h]=c;S_[c]=0;U_[h]=h;D_[h]=h;}
    R_[0]=1;L_[0]=nreg;L_[1]=0;R_[nreg]=0;
    for(int c=1;c<=nreg;c++){ L_[c]=c-1; R_[c]=c+1; }
    R_[nreg]=0; L_[0]=nreg;
    colsLeft=nreg;
    int nn=nreg+1;
    for(int i=0;i<candN;i++){
      int first=nn;
      for(int k=0;k<7;k++){
        int c=candC[k][i]; int node=nn++; int h=c+1;
        if(nn>=NNMAX){fprintf(stderr,"NN overflow\n");exit(1);}
        COL_[node]=c; ROWO_[node]=candPl[i];
        U_[node]=U_[h]; D_[node]=h; D_[U_[h]]=node; U_[h]=node; S_[c]++;
        if(k==0){L_[node]=node;R_[node]=node;}
        else {L_[node]=L_[first];R_[node]=first;R_[L_[first]]=node;L_[first]=node;}
      }
    }
    /* init best with current packing */
    bestCnt = allowEq ? nrem-1 : nrem; /* DFS records solutions with curCnt>bestCnt */
    curCnt=0; nodes=0;
    dfs();
    /* bestSol holds the found solution with bestCnt pieces if better than initial */
    if(bestCnt>=nrem && bestCnt>0){
      /* accept: remove old pieces, install new */
      for(int i=0;i<nrem;i++){int s=removed[i];int p=slotPl[s];for(int k=0;k<7;k++)cellPiece[PLcell[p][k]]=-1;}
      int newn=nslots;
      for(int i=0;i<bestCnt;i++){
        int s;
        if(i<nrem) s=removed[i];
        else { if(newn>=MAXSLOT){fprintf(stderr,"slot overflow\n");exit(1);} s=newn++; }
        slotPl[s]=bestSol[i];
        for(int k=0;k<7;k++) cellPiece[PLcell[bestSol[i]][k]]=s;
        used[s]=1;
      }
      nslots=newn;
      for(int i=0;i<MAXSLOT;i++) used[i]=0;
      for(int c=0;c<NC;c++) if(cellPiece[c]>=0) used[cellPiece[c]]=1;
      /* compact unused slots */
      int w2=0;
      for(int s=0;s<newn;s++){ slotMap[s]=-1; }
      for(int s=0;s<newn;s++) if(used[s]) slotMap[s]=w2++;
      if(w2!=newn){
        for(int s=0;s<newn;s++) if(used[s] && slotMap[s]!=s) slotPl[slotMap[s]]=slotPl[s];
        for(int c=0;c<NC;c++) if(cellPiece[c]>=0) cellPiece[c]=slotMap[cellPiece[c]];
        nslots=w2;
      }
      if(nslots>bestTotal){
        bestTotal=nslots;
        fprintf(stderr,"it=%lld pieces=%d nodes=%lld nreg=%d\n",it,nslots,nodes,nreg);
        FILE*f=fopen(out,"w");
        for(int s=0;s<nslots;s++){int p=slotPl[s];for(int k=0;k<7;k++){int c=PLcell[p][k];fprintf(f,"%d %d%c",c%N,c/N,k==6?'\n':' ');}}
        fclose(f);
      }
    }
  }
  fprintf(stderr,"final pieces=%d\n",bestTotal);
  return 0;
}
