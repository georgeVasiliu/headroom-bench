#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int W=47,H=47,N;
#define MAXP 400
int shape[8][7][2]; int nsh;
int sw[8],sh[8]; /* bounding box */

/* ---------- state ---------- */
int board[4096];      /* 0 = empty, else piece id (1..P) */
int pc[400][7];       /* cells of piece id-1 */
int P=0;
int bestP=0; int bestpc[400][7]; int bestn=0;

static unsigned long long rs=88172645463325252ULL;
static unsigned long long rnd(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static int rndi(int n){return (int)(rnd()%n);}

clock_t t0; double tl;

/* ---------- shape generation ---------- */
void norm(int s[7][2],int o[7][2]){int mx=1<<30,my=1<<30,i;for(i=0;i<7;i++){if(s[i][0]<mx)mx=s[i][0];if(s[i][1]<my)my=s[i][1];}for(i=0;i<7;i++){o[i][0]=s[i][0]-mx;o[i][1]=s[i][1]-my;}}
void gen(){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2],t[7][2],i,j;
  for(i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  nsh=0;
  for(int r=0;r<4;r++){
    for(i=0;i<7;i++){t[i][0]=cur[i][1];t[i][1]=-cur[i][0];}
    for(i=0;i<7;i++){cur[i][0]=t[i][0];cur[i][1]=t[i][1];}
    for(int m=0;m<2;m++){
      int s2[7][2];for(i=0;i<7;i++){s2[i][0]=m?-cur[i][0]:cur[i][0];s2[i][1]=cur[i][1];}
      int o[7][2];norm(s2,o);int dup=0;
      for(int k=0;k<nsh;k++){int cnt=0;for(i=0;i<7;i++)for(j=0;j<7;j++)if(o[i][0]==shape[k][j][0]&&o[i][1]==shape[k][j][1]){cnt++;break;}if(cnt==7)dup=1;}
      if(!dup){for(i=0;i<7;i++){shape[nsh][i][0]=o[i][0];shape[nsh][i][1]=o[i][1];}nsh++;}
    }
  }
  for(int s=0;s<nsh;s++){int mw=0,mh=0;for(i=0;i<7;i++){if(shape[s][i][0]>mw)mw=shape[s][i][0];if(shape[s][i][1]>mh)mh=shape[s][i][1];}sw[s]=mw+1;sh[s]=mh+1;}
}

/* ---------- torus tiling of 7x14 to get a periodic pattern ---------- */
#define TW 7
#define TH 14
int tsh[64],tox[64],toy[64],tnt=0;
int tcell[TW*TH];
int tplc[2000][7]; int tpln=0; int tpls[2000],tplox[2000],tploy[2000];
int tstart[TW*TH+1],tlist[2000*7];
int trec(int depth){
  int i=0;while(i<TW*TH&&tcell[i])i++;
  if(i>=TW*TH){tnt=depth;return 1;}
  for(int k=tstart[i];k<tstart[i+1];k++){
    int p=tlist[k];int ok=1;
    int *cc=tplc[p];
    for(int j=0;j<7;j++) if(tcell[cc[j]]) {ok=0;break;}
    if(!ok)continue;
    for(int j=0;j<7;j++)tcell[cc[j]]=1;
    tsh[depth]=tpls[p];tox[depth]=tplox[p];toy[depth]=tploy[p];
    if(trec(depth+1))return 1;
    for(int j=0;j<7;j++)tcell[cc[j]]=0;
  }
  return 0;
}
int buildtorus(){
  tpln=0;
  for(int s=0;s<nsh;s++)for(int ox=0;ox<TW;ox++)for(int oy=0;oy<TH;oy++){
    int m[7][2],dup=0;
    for(int i=0;i<7;i++){m[i][0]=(ox+shape[s][i][0])%TW;m[i][1]=(oy+shape[s][i][1])%TH;}
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(m[i][0]==m[j][0]&&m[i][1]==m[j][1])dup=1;
    if(dup)continue;
    for(int i=0;i<7;i++)tplc[tpln][i]=m[i][1]*TW+m[i][0];
    tpls[tpln]=s;tplox[tpln]=ox;tploy[tpln]=oy;tpln++;
  }
  int cnt[TW*TH];memset(cnt,0,sizeof cnt);
  for(int p=0;p<tpln;p++)for(int j=0;j<7;j++)cnt[tplc[p][j]]++;
  tstart[0]=0;for(int i=0;i<TW*TH;i++)tstart[i+1]=tstart[i]+cnt[i];
  int fill[TW*TH];memset(fill,0,sizeof fill);
  for(int p=0;p<tpln;p++)for(int j=0;j<7;j++){int c=tplc[p][j];tlist[tstart[c]+fill[c]++]=p;}
  memset(tcell,0,sizeof tcell);
  tnt=0;
  return trec(0);
}

/* ---------- placing ---------- */
int fits(int s,int ox,int oy){
  if(ox<0||oy<0||ox+sw[s]>W||oy+sh[s]>H)return 0;
  for(int i=0;i<7;i++) if(board[(oy+shape[s][i][1])*W+ox+shape[s][i][0]]) return 0;
  return 1;
}
void place(int s,int ox,int oy){
  P++;
  for(int i=0;i<7;i++){int c=(oy+shape[s][i][1])*W+ox+shape[s][i][0];pc[P-1][i]=c;board[c]=P;}
}
void snapshot(){memcpy(bestpc,pc,sizeof(int)*7*P);bestn=P;bestP=P;}
void savefile(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<bestn;i++){for(int j=0;j<7;j++)fprintf(f,"%d %d ",bestpc[i][j]%W,bestpc[i][j]/W);fprintf(f,"\n");}
  fclose(f);
}

/* ---------- DFS max coverage on free cells ---------- */
int curcnt; int afree; int bestiter; int iterpc[400][7]; int itern;
int nodes; long long nodecap;
int rec(int pos){
  nodes++;
  if(nodes>nodecap) return 0;
  if(curcnt + afree/7 <= bestiter) return 0;
  while(pos<N && board[pos]) pos++;
  if(pos>=N){ if(curcnt>bestiter){bestiter=curcnt;memcpy(iterpc,pc,sizeof(int)*7*curcnt);itern=curcnt;} return 1;}
  /* candidate placements covering pos: iterate all shapes/orientations */
  int bx=pos%W, by=pos/W;
  for(int s=0;s<nsh;s++){
    /* the cell (bx,by) must be one of the shape cells */
    for(int ci=0;ci<7;ci++){
      int ox=bx-shape[s][ci][0], oy=by-shape[s][ci][1];
      if(ox<0||oy<0||ox+sw[s]>W||oy+sh[s]>H) continue;
      int ok=1;
      for(int i=0;i<7;i++){ if(board[(oy+shape[s][i][1])*W+ox+shape[s][i][0]]){ok=0;break;} }
      if(!ok)continue;
      int cells[7];
      for(int i=0;i<7;i++){cells[i]=(oy+shape[s][i][1])*W+ox+shape[s][i][0];}
      for(int i=0;i<7;i++) board[cells[i]]=curcnt+1;
      for(int i=0;i<7;i++) pc[curcnt][i]=cells[i];
      curcnt++; afree-=7;
      if(rec(pos+1)){
        curcnt--; afree+=7;
        for(int i=0;i<7;i++) board[cells[i]]=0;
        return 1;
      }
      curcnt--; afree+=7;
      for(int i=0;i<7;i++) board[cells[i]]=0;
    }
  }
  afree--;
  int r=rec(pos+1);
  afree++;
  return r;
}

int main(int argc,char**argv){
  tl=atof(argv[1]);
  gen();
  if(!buildtorus()){printf("no torus tiling\n");return 1;}
  N=W*H;
  memset(board,0,sizeof board);
  /* periodic init */
  for(int b=0;b<5;b++)for(int a=0;a<8;a++){
    for(int t=0;t<tnt;t++){
      int ox=tox[t]+a*TW, oy=toy[t]+b*TH;
      if(fits(tsh[t],ox,oy)) place(tsh[t],ox,oy);
    }
  }
  snapshot();
  printf("init P=%d\n",P); fflush(stdout);
  savefile("best.txt");
  t0=clock();
  long long iters=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tl) break;
    iters++;
    /* pick window centred on a random empty cell */
    int ec[4096],nec=0;
    for(int i=0;i<N;i++) if(!board[i]) ec[nec++]=i;
    if(nec==0) break;
    int t=rndi(nec); int cx=ec[t]%W, cy=ec[t]/W;
    int sz=6+rndi(9);
    int x0=cx-rndi(sz); int y0=cy-rndi(sz);
    if(x0<0)x0=0; if(y0<0)y0=0; if(x0+sz>W)x0=W-sz; if(y0+sz>H)y0=H-sz;
    /* snapshot full state */
    int sb[4096]; memcpy(sb,board,sizeof board);
    int spc[400][7]; memcpy(spc,pc,sizeof pc); int sP=P;
    /* collect pieces intersecting window */
    static char rmflag[512];
    memset(rmflag,0,sizeof rmflag);
    int nrem=0;
    for(int y=y0;y<y0+sz;y++)for(int x=x0;x<x0+sz;x++){
      int id=board[y*W+x];
      if(id>0&&!rmflag[id]){rmflag[id]=1;nrem++;}
    }
    static char act[4096];
    memset(act,0,sizeof act);
    for(int y=y0;y<y0+sz;y++)for(int x=x0;x<x0+sz;x++) act[y*W+x]=1;
    for(int id=1;id<=P;id++) if(rmflag[id]) for(int j=0;j<7;j++) act[pc[id-1][j]]=1;
    for(int id=1;id<=P;id++) if(rmflag[id]) for(int j=0;j<7;j++) board[pc[id-1][j]]=0;
    { int np=0;
      for(int id=1;id<=P;id++) if(!rmflag[id]){ for(int j=0;j<7;j++) pc[np][j]=pc[id-1][j]; for(int j=0;j<7;j++) board[pc[np][j]]=np+1; np++; }
      P=np; }
    /* clear window */
    for(int y=y0;y<y0+sz;y++)for(int x=x0;x<x0+sz;x++) board[y*W+x]=0;
    /* freeze free cells outside active region */
    for(int y=0;y<H;y++)for(int x=0;x<W;x++){
      int i=y*W+x;
      if(board[i]) continue;
      if(act[i]) continue;
      board[i]=-1;
    }
    afree=0; for(int i=0;i<N;i++) if(!board[i]) afree++;
    curcnt=P; bestiter=P; itern=P;
    nodes=0; nodecap=400000;
    rec(0);
    if(iters<6) fprintf(stderr,"DBG sz %d nrem %d Ppost %d afree %d nodes %d itern %d\n",sz,nrem,P,afree,nodes,itern);
    if(itern<=P && (rnd()&3)==0){ /* diversify: accept equal rearrangement */
      curcnt=P; bestiter=P-1; itern=P; nodes=0; nodecap=20000;
      rec(0);
    }

    /* apply */
    if(itern>P || (itern==P && (rnd()&1))){
      /* rebuild board from iterpc (which includes all pieces) */
      for(int i=0;i<N;i++) if(board[i]) board[i]=0;
      for(int i=0;i<itern;i++) for(int j=0;j<7;j++) board[iterpc[i][j]]=i+1;
      memcpy(pc,iterpc,sizeof(int)*7*itern); P=itern;
    } else {
      memcpy(board,sb,sizeof board); memcpy(pc,spc,sizeof pc); P=sP;
    }
    if(P>bestn){ snapshot(); savefile("best.txt"); printf("iter %lld best %d time %.2f\n",iters,P,(double)(clock()-t0)/CLOCKS_PER_SEC); fflush(stdout); }
  }
  printf("final best %d iters %lld\n",bestn,iters);
  savefile("best.txt");
  return 0;
}
