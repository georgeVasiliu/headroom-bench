#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static const int PX[7]={0,0,0,0,1,2,2}, PY[7]={0,1,2,3,1,0,1};
int sh[8][7][2]; int nsh=0;
#define N 47
#define NC (N*N)
int *pl; int np;
int tlHead[NC], *tlNext; int *pMinX,*pMinY;
int *cP[NC]; int cCnt[NC];
char occ[NC];
int solId[400]; int nSol;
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
void setup(){
  pl=malloc(sizeof(int)*7*30000);
  for(int i=0;i<NC;i++){cCnt[i]=0;cP[i]=malloc(sizeof(int)*600);tlHead[i]=-1;}
  tlNext=malloc(sizeof(int)*30000); pMinX=malloc(sizeof(int)*30000); pMinY=malloc(sizeof(int)*30000);
  np=0;
  for(int s=0;s<nsh;s++){int mw=0,mh=0;for(int i=0;i<7;i++){if(sh[s][i][0]>mw)mw=sh[s][i][0];if(sh[s][i][1]>mh)mh=sh[s][i][1];}
   for(int ty=0;ty+mh<N;ty++)for(int tx=0;tx+mw<N;tx++){int*pp=pl+np*7;
    for(int i=0;i<7;i++)pp[i]=(ty+sh[s][i][1])*N+tx+sh[s][i][0];
    for(int i=0;i<7;i++)cP[pp[i]][cCnt[pp[i]]++]=np;
    int tl=ty*N+tx; tlNext[np]=tlHead[tl]; tlHead[tl]=np; pMinX[np]=tx;pMinY[np]=ty;
    np++;}}
}
int WX,WY,WW,WH;
int lcell[2400]; int ncell;
int lid[NC];
int lpl[20000][7]; int lpid[20000]; int nlpl;
int lcBuf[2400*300]; int lcN[2400];
int lAvail[20000], lcAv[2400]; char locc[2400]; int lfree;
int lbest; int lbestSel[400]; int lsel[400]; int lsp;
long lnodes, llim; int lholesLeft;
void lbuild(){
  ncell=0;
  for(int y=WY;y<WY+WH;y++)for(int x=WX;x<WX+WW;x++){int c=y*N+x; if(!occ[c]){lid[c]=ncell;lcell[ncell++]=c;}}
  nlpl=0;
  for(int y=WY;y<WY+WH;y++)for(int x=WX;x<WX+WW;x++){
    for(int q=tlHead[y*N+x];q>=0;q=tlNext[q]){
      if(pMinY[q]+ (0) <WY) continue;
      int ok=1; int *pp=pl+q*7; int loc[7];
      for(int i=0;i<7;i++){int cc=pp[i]; int yy=cc/N,xx=cc%N;
        if(xx<WX||xx>=WX+WW||yy<WY||yy>=WY+WH||occ[cc]){ok=0;break;}
        loc[i]=lid[cc];}
      if(ok){memcpy(lpl[nlpl],loc,sizeof loc); lpid[nlpl]=q; nlpl++;}
    }}
  for(int i=0;i<ncell;i++)lcN[i]=0;
  for(int q=0;q<nlpl;q++)for(int i=0;i<7;i++){int c=lpl[q][i]; lcBuf[c*300+lcN[c]++]=q;}
  for(int i=0;i<ncell;i++){locc[i]=0; lcAv[i]=lcN[i];}
  for(int q=0;q<nlpl;q++)lAvail[q]=7;
  lfree=ncell; lsp=0;
}
static inline void covCell(int c){
  int *L=lcBuf+c*300; int n=lcN[c];
  for(int k=0;k<n;k++){int p=L[k]; if(lAvail[p]==7){lAvail[p]=6; int*pp=lpl[p]; for(int j=0;j<7;j++)lcAv[pp[j]]--;} else lAvail[p]--;}
}
static inline void uncovCell(int c){
  int *L=lcBuf+c*300; int n=lcN[c];
  for(int k=0;k<n;k++){int p=L[k]; if(lAvail[p]==6){lAvail[p]=7; int*pp=lpl[p]; for(int j=0;j<7;j++)lcAv[pp[j]]++;} else lAvail[p]++;}
}
void lplace(int q){for(int i=0;i<7;i++){int c=lpl[q][i]; locc[c]=1; lfree--; covCell(c);}}
void lunplace(int q){for(int i=6;i>=0;i--){int c=lpl[q][i]; uncovCell(c); locc[c]=0; lfree++;}}
void lhole(int c){locc[c]=2; lfree--; covCell(c);}
void lunhole(int c){uncovCell(c); locc[c]=0; lfree++;}
void ldfs(int placed){
  if(++lnodes>llim) return;
  if(placed + lfree/7 <= lbest) return;
  int bc=-1,bv=1<<30;
  for(int c=0;c<ncell;c++) if(!locc[c]&&lcAv[c]<bv){bv=lcAv[c];bc=c;if(bv<=0)break;}
  if(bc<0){ if(placed>lbest){lbest=placed; memcpy(lbestSel,lsel,sizeof(int)*lsp);} return; }
  if(bv==0){ if(lholesLeft>0){lholesLeft--;lhole(bc);ldfs(placed);lunhole(bc);lholesLeft++;} return;}
  int *L=lcBuf+bc*300; int n=lcN[bc];
  int cand[600],nc=0;
  for(int k=0;k<n;k++){int q=L[k]; if(lAvail[q]==7)cand[nc++]=q;}
  for(int k=nc-1;k>0;k--){int j=rnd(k+1);int t=cand[k];cand[k]=cand[j];cand[j]=t;}
  for(int k=0;k<nc;k++){int q=cand[k]; lplace(q); lsel[lsp++]=q; ldfs(placed+1); lsp--; lunplace(q); if(lnodes>llim)return;}
  if(lholesLeft>0){lholesLeft--;lhole(bc);ldfs(placed);lunhole(bc);lholesLeft++;}
}
int gsel[400]; int gcnt;
int lgreedy(int holes){
  lholesLeft=holes; lsp=0;
  while(1){
    int bc=-1,bv=1<<30;
    for(int c=0;c<ncell;c++) if(!locc[c]&&lcAv[c]<bv){bv=lcAv[c];bc=c;if(bv<=0)break;}
    if(bc<0)break;
    if(bv==0){ lhole(bc); continue; }
    int *L=lcBuf+bc*300; int n=lcN[bc]; int cand[600],nc=0;
    for(int k=0;k<n;k++){int q=L[k]; if(lAvail[q]==7)cand[nc++]=q;}
    int q=cand[rnd(nc)];
    lplace(q); lsel[lsp++]=q;
  }
  gcnt=lsp; memcpy(gsel,lsel,sizeof(int)*lsp);
  for(int i=lsp-1;i>=0;i--) lunplace(lsel[i]);
  for(int c=0;c<ncell;c++) if(locc[c]==2) lunhole(c);
  lsp=0;
  return gcnt;
}
int solveWin(int x,int y,int w,int h,long lim,int holes,int *outSel){
  WX=x;WY=y;WW=w;WH=h; lbuild();
  lgreedy(holes);
  lbest=gcnt; memcpy(lbestSel,gsel,sizeof(int)*gcnt); lsp=0;
  lnodes=0; llim=lim; lholesLeft=holes;
  ldfs(0);
  for(int i=0;i<lbest;i++) outSel[i]=lpid[lbestSel[i]];
  return lbest;
}
void saveBest(const char*p){
  FILE*f=fopen(p,"w"); if(!f)return;
  for(int i=0;i<nSol;i++){int*q=pl+solId[i]*7;for(int j=0;j<7;j++)fprintf(f,"%d %d%c",q[j]%N,q[j]/N,j==6?'\n':' ');}
  fclose(f);
}
int main(int argc,char**argv){
  genshapes(); setup();
  double tl=atof(argv[1]); unsigned long long seed=strtoull(argv[2],0,10); const char*outp=argv[3];
  int wmin=atoi(argv[4]), wmax=atoi(argv[5]);
  long nodeLim = argc>6?atol(argv[6]):2000;
  int holes = argc>7?atoi(argv[7]):6;
  rs^=seed*2654435761ULL+99;
  int tmpSel[400];
  if(!strcmp(argv[1],"region")){
    int RW=atoi(argv[2]),RH=atoi(argv[3]); long lim=atol(argv[4]); int hol=atoi(argv[5]);
    rs^=strtoull(argv[6],0,10)*2654435761ULL+7;
    memset(occ,0,sizeof occ); nSol=0;
    int nn=solveWin(0,0,RW,RH,lim,hol,tmpSel);
    printf("region %dx%d cells=%d pieces=%d dens=%.4f\n",RW,RH,RW*RH,nn,(double)nn*7/(RW*RH));
    return 0;
  }
  // initial solution: solve whole board as one window with greedy only (lim=0)
  memset(occ,0,sizeof occ); nSol=0;
  const char*initf = argc>8?argv[8]:0;
  if(initf){
    FILE*f=fopen(initf,"r");
    if(f){ int v[14];
      while(1){ int k=0; for(;k<14;k++) if(fscanf(f,"%d",&v[k])!=1) break;
        if(k<14) break;
        int cells[7]; int mn=1<<30;
        for(int i=0;i<7;i++){cells[i]=v[2*i+1]*N+v[2*i]; if(cells[i]<mn)mn=cells[i];}
        int *L=cP[mn]; int found=-1;
        for(int i=0;i<cCnt[mn];i++){int q=L[i]; int *pp=pl+q*7; int m2=0; char tmp2[7];
          for(int a=0;a<7;a++){tmp2[a]=0;for(int b=0;b<7;b++) if(pp[b]==cells[a])tmp2[a]=1; if(!tmp2[a])m2=1;}
          if(!m2){found=q;break;}}
        if(found>=0){int*q=pl+found*7;for(int j=0;j<7;j++)occ[q[j]]=1;solId[nSol++]=found;}
      }
      fclose(f);
    }
  } else {
    int nn=solveWin(0,0,N,N,0,holes,tmpSel);
    for(int i=0;i<nn;i++){int*q=pl+tmpSel[i]*7;for(int j=0;j<7;j++)occ[q[j]]=1;solId[nSol++]=tmpSel[i];}
  }
  int bestN=nSol; saveBest(outp);
  fprintf(stderr,"init %d\n",bestN);
  clock_t t0=clock();
  int it=0;
  static int tmp[500];
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tl) break;
    it++;
    int w=wmin+rnd(wmax-wmin+1), h=wmin+rnd(wmax-wmin+1);
    int x,y;
    if(rnd(100)<70){
      int empt[2500],ne=0;
      for(int c=0;c<NC;c++) if(!occ[c]) empt[ne++]=c;
      if(ne>0){int c=empt[rnd(ne)]; x=c%N-w/2; y=c/N-h/2;
        if(x<0)x=0; if(y<0)y=0; if(x+w>N)x=N-w; if(y+h>N)y=N-h;}
      else {x=rnd(N-w+1);y=rnd(N-h+1);}
    } else {x=rnd(N-w+1);y=rnd(N-h+1);}
    int removed[400], nrem=0;
    for(int i=0;i<nSol;i++){int*q=pl+solId[i]*7; int hit=0;
      for(int j=0;j<7;j++){int cx=q[j]%N, cy=q[j]/N; if(cx>=x&&cx<x+w&&cy>=y&&cy<y+h){hit=1;break;}}
      if(hit)removed[nrem++]=solId[i];}
    int x0=x,y0=y,x1=x+w-1,y1=y+h-1;
    for(int i=0;i<nrem;i++){int*q=pl+removed[i]*7;for(int j=0;j<7;j++){occ[q[j]]=0;int cx=q[j]%N,cy=q[j]/N; if(cx<x0)x0=cx;if(cx>x1)x1=cx;if(cy<y0)y0=cy;if(cy>y1)y1=cy;}}
    int nn=solveWin(x0,y0,x1-x0+1,y1-y0+1,nodeLim,holes,tmpSel);
    if(nn>=nrem){
      for(int i=0;i<nn;i++){int*q=pl+tmpSel[i]*7;for(int j=0;j<7;j++)occ[q[j]]=1;}
      int ns=0;
      for(int i=0;i<nSol;i++){int keep=1;for(int k=0;k<nrem;k++)if(solId[i]==removed[k]){keep=0;break;} if(keep)tmp[ns++]=solId[i];}
      for(int i=0;i<nn;i++)tmp[ns++]=tmpSel[i];
      memcpy(solId,tmp,sizeof(int)*ns); nSol=ns;
      if(nSol>bestN){bestN=nSol; saveBest(outp); fprintf(stderr,"it=%d best=%d\n",it,bestN);}
    } else {
      for(int i=0;i<nrem;i++){int*q=pl+removed[i]*7;for(int j=0;j<7;j++)occ[q[j]]=1;}
    }
  }
  printf("final %d iters %d\n",bestN,it);
  saveBest(outp);
  return 0;
}
