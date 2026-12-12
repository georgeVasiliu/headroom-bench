#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define NC (N*N)
#define MAXPL 16000
#define MAXT 2000000
int O[8][7][2]; int oc;
int PL[MAXPL][7]; int np;
int cpStart[NC+1], cpList[MAXPL*7];
char alive[MAXPL]; int cnt[NC]; unsigned char st[NC]; char inR[NC];
int trailT[MAXT], trailV[MAXT]; int ttop;
int rcells[NC]; int rcount;
int budgetLeft; long long nodes, nodeLim;
int solStk[400]; int solTop;
int newPieces[400][7]; int newCnt;
unsigned long long rng=88172645463325252ULL;
static inline unsigned int xr(){ rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; return (unsigned int)(rng>>33);}
/* current solution */
int curPiece[400][7]; int curN;
unsigned char occ[NC];
void mkp(){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int seen[8][7][2]; int ns=0; int cur[7][2];
  for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){int a=cur[i][0],b=cur[i][1];cur[i][0]=b;cur[i][1]=-a;}
    for(int m=0;m<2;m++){
      int t[7][2];
      for(int i=0;i<7;i++){t[i][0]=m?-cur[i][0]:cur[i][0];t[i][1]=cur[i][1];}
      int mx=99,my=99;
      for(int i=0;i<7;i++){if(t[i][0]<mx)mx=t[i][0];if(t[i][1]<my)my=t[i][1];}
      for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
      int dup=0;
      for(int s=0;s<ns;s++){int same=1;for(int i=0;i<7;i++)if(seen[s][i][0]!=t[i][0]||seen[s][i][1]!=t[i][1]){same=0;break;}if(same){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){seen[ns][i][0]=t[i][0];seen[ns][i][1]=t[i][1];}ns++;}
    }
  }
  oc=ns; for(int s=0;s<ns;s++)for(int i=0;i<7;i++){O[s][i][0]=seen[s][i][0];O[s][i][1]=seen[s][i][1];}
}
void build(){
  np=0;
  for(int o=0;o<oc;o++){
    int w=0,h=0;
    for(int i=0;i<7;i++){if(O[o][i][0]>w)w=O[o][i][0];if(O[o][i][1]>h)h=O[o][i][1];}
    for(int oy=0;oy+h<N;oy++)for(int ox=0;ox+w<N;ox++){
      for(int i=0;i<7;i++)PL[np][i]=(oy+O[o][i][1])*N+(ox+O[o][i][0]);
      np++;
    }
  }
  memset(cpStart,0,sizeof(int)*(NC+1));
  for(int p=0;p<np;p++)for(int i=0;i<7;i++)cpStart[PL[p][i]+1]++;
  for(int c=0;c<NC;c++)cpStart[c+1]+=cpStart[c];
  int *f=malloc(sizeof(int)*(NC+1)); memcpy(f,cpStart,sizeof(int)*(NC+1));
  for(int p=0;p<np;p++)for(int i=0;i<7;i++)cpList[f[PL[p][i]]++]=p;
  free(f);
}
void killPl(int q){
  alive[q]=0; trailT[ttop]=0; trailV[ttop]=q; ttop++;
  for(int i=0;i<7;i++){int d=PL[q][i]; if(st[d]==0) cnt[d]--;}
}
int propagate(){
  static int qq[NC]; int qn=0;
  for(int i=0;i<rcount;i++){int c=rcells[i]; if(st[c]==0&&cnt[c]==0) qq[qn++]=c;}
  while(qn>0){
    int c=qq[--qn];
    if(!inR[c]||st[c]!=0||cnt[c]!=0) continue;
    if(budgetLeft<=0) return 0;
    budgetLeft--; st[c]=2; trailT[ttop]=2; trailV[ttop]=c; ttop++;
    for(int k=cpStart[c];k<cpStart[c+1];k++){int q=cpList[k]; if(alive[q]){ killPl(q);
        for(int i=0;i<7;i++){int d=PL[q][i]; if(inR[d]&&st[d]==0&&cnt[d]==0) qq[qn++]=d;} }}
  }
  return 1;
}
void placePl(int p){
  for(int i=0;i<7;i++){int c=PL[p][i]; st[c]=1; trailT[ttop]=1; trailV[ttop]=c; ttop++;}
  for(int i=0;i<7;i++){int c=PL[p][i];
    for(int k=cpStart[c];k<cpStart[c+1];k++){int q=cpList[k]; if(alive[q]) killPl(q);} }
}
void undoTo(int mark){
  while(ttop>mark){ ttop--; int t=trailT[ttop], v=trailV[ttop];
    if(t==0){ alive[v]=1; for(int i=0;i<7;i++){int d=PL[v][i]; if(st[d]==0) cnt[d]++;} }
    else if(t==1){ st[v]=0; }
    else { st[v]=0; budgetLeft++; }
  }
}
int dfs(){
  nodes++;
  if(nodes>nodeLim) return 0;
  if(!propagate()) return 0;
  int bestc=-1,bc=1<<30;
  for(int i=0;i<rcount;i++){int c=rcells[i]; if(st[c]==0&&cnt[c]<bc){bc=cnt[c];bestc=c;} }
  if(bestc<0) return 1;
  if(bc==0) return 0;
  int mark=ttop;
  static int idxs[3000];
  int ni=0;
  for(int k=cpStart[bestc];k<cpStart[bestc+1];k++){int q=cpList[k]; if(alive[q]) idxs[ni++]=q;}
  for(int i=ni-1;i>0;i--){int j=xr()%(i+1); int t=idxs[i];idxs[i]=idxs[j];idxs[j]=t;}
  for(int i=0;i<ni;i++){
    int q=idxs[i]; if(!alive[q])continue;
    placePl(q); solStk[solTop++]=q;
    if(dfs()){ return 1; }
    solTop--;
    undoTo(mark);
    if(nodes>nodeLim) return 0;
  }
  if(budgetLeft>0){
    budgetLeft--; st[bestc]=2; trailT[ttop]=2; trailV[ttop]=bestc; ttop++;
    if(dfs()) return 1;
    undoTo(mark);
  }
  return 0;
}
/* setup region for given window; returns number of removed pieces, fills Rmask */
int removed[400]; int nremoved;
int setupR(int x0,int y0,int w,int h){
  // pieces intersecting window
  nremoved=0;
  memset(inR,0,NC);
  int mark[400];
  for(int i=0;i<curN;i++){
    int hit=0;
    for(int j=0;j<7;j++){int c=curPiece[i][j]; int x=c%N,y=c/N; if(x>=x0&&x<x0+w&&y>=y0&&y<y0+h){hit=1;break;}}
    if(hit){ removed[nremoved++]=i; for(int j=0;j<7;j++) inR[curPiece[i][j]]=1; }
  }
  int holes=0;
  for(int y=y0;y<y0+h;y++)for(int x=x0;x<x0+w;x++){int c=y*N+x; if(!occ[c]&&!inR[c]){inR[c]=1;holes++;}}
  rcount=0;
  for(int c=0;c<NC;c++) if(inR[c]) rcells[rcount++]=c;
  return holes;
}
void applySolution(){
  // remove 'removed' pieces from curPiece, add solStk[0..solTop-1]
  static int keep[400]; int kn=0; char remflag[400]; memset(remflag,0,sizeof(remflag));
  for(int i=0;i<nremoved;i++) remflag[removed[i]]=1;
  for(int i=0;i<curN;i++) if(!remflag[i]) keep[kn++]=i;
  static int tmp[400][7]; int tn=0;
  for(int i=0;i<kn;i++) memcpy(tmp[tn++],curPiece[keep[i]],sizeof(int)*7);
  for(int i=0;i<solTop;i++) memcpy(tmp[tn++],PL[solStk[i]],sizeof(int)*7);
  memcpy(curPiece,tmp,sizeof(int)*7*tn); curN=tn;
  memset(occ,0,NC);
  for(int i=0;i<curN;i++)for(int j=0;j<7;j++) occ[curPiece[i][j]]=1;
}
void writeSol(const char*path){
  FILE*f=fopen(path,"w");
  for(int i=0;i<curN;i++){
    int xs[7],ys[7];
    for(int j=0;j<7;j++){xs[j]=curPiece[i][j]%N; ys[j]=curPiece[i][j]/N;}
    // print sorted by y then x
    for(int a=0;a<7;a++)for(int b=a+1;b<7;b++)if(ys[b]<ys[a]||(ys[b]==ys[a]&&xs[b]<xs[a])){int t=xs[a];xs[a]=xs[b];xs[b]=t;t=ys[a];ys[a]=ys[b];ys[b]=t;}
    for(int j=0;j<7;j++) fprintf(f,"%d %d ",xs[j],ys[j]);
    fprintf(f,"\n");
  }
  fclose(f);
}
int greedy(int noise){
  memset(occ,0,NC); curN=0;
  int count=0;
  int cand[400][7]; int nc;
  for(int i=0;i<NC;i++){
    if(occ[i])continue;
    int fx=i%N, fy=i/N; nc=0;
    for(int o=0;o<oc;o++){
      int w=0,h=0;
      for(int j=0;j<7;j++){if(O[o][j][0]>w)w=O[o][j][0];if(O[o][j][1]>h)h=O[o][j][1];}
      for(int ox=fx-w;ox<=fx;ox++)for(int oy=fy-h;oy<=fy;oy++){
        int ok=1; int cs[7];
        for(int j=0;j<7;j++){int x=ox+O[o][j][0],y=oy+O[o][j][1];
          if(x<0||y<0||x>=N||y>=N||occ[y*N+x]){ok=0;break;} cs[j]=y*N+x;}
        if(!ok)continue;
        for(int j=0;j<7;j++)cand[nc][j]=cs[j]; nc++;
      }
    }
    if(nc==0){occ[i]=2;continue;}
    int pick= noise? xr()%nc : 0;
    for(int j=0;j<7;j++) occ[cand[pick][j]]=1;
    memcpy(curPiece[curN++],cand[pick],sizeof(int)*7);
    count++;
  }
  return count;
}
int main(int argc,char**argv){
  mkp(); build();
  double tlim=atof(argv[1]);
  int seed=atoi(argv[2]);
  rng = 88172645463325252ULL ^ (unsigned long long)seed*2654435761ULL;
  clock_t t0=clock();
  { FILE*f=fopen("/work/best2.txt","r");
    if(f){ int v[14]; curN=0; while(1){ int got=0; for(int i=0;i<14;i++){ if(fscanf(f,"%d",&v[i])!=1){got=-1;break;} got++; } if(got<14)break;
        for(int i=0;i<7;i++) curPiece[curN][i]=v[2*i+1]*N+v[2*i]; curN++; }
      fclose(f); printf("loaded %d pieces\n",curN); }
  }
  if(curN>0){ memset(occ,0,NC); for(int i=0;i<curN;i++)for(int j=0;j<7;j++)occ[curPiece[i][j]]=1; }
  else {
  // initial greedy with restarts
  int bg=0; static int saved[400][7]; int savedN=0;
  for(int t=0;t<200;t++){int c=greedy(1); if(c>bg){bg=c; memcpy(saved,curPiece,sizeof(int)*7*curN); savedN=curN; printf("init greedy %d\n",c); fflush(stdout);} }
  memcpy(curPiece,saved,sizeof(int)*7*savedN); curN=savedN;
  memset(occ,0,NC); for(int i=0;i<curN;i++)for(int j=0;j<7;j++)occ[curPiece[i][j]]=1;
  writeSol("/work/best2.txt");
  }
  printf("start LNS with %d pieces, holes %d\n",curN,NC-7*curN); fflush(stdout);
  long long iters=0; int noimp=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlim) break;
    iters++;
    int w=6+xr()%6, h=6+xr()%6;
    int hx,hy;
    /* pick a random hole */
    int tries=0;
    do{ int c=xr()%NC; hx=c%N; hy=c/N; tries++; }while(occ[(hy)*N+hx]!=0 && tries<50);
    int x0=hx-(int)(xr()%w), y0=hy-(int)(xr()%h);
    if(x0<0)x0=0; if(y0<0)y0=0; if(x0>N-w)x0=N-w; if(y0>N-h)y0=N-h;
    int holes=setupR(x0,y0,w,h);
    if(nremoved==0||holes<7) continue;
    budgetLeft = holes-7;
    // init state
    ttop=0; solTop=0;
    memset(alive,1,np);
    for(int ii=0;ii<rcount;ii++) st[rcells[ii]]=0; 
    // compute cnt for inR cells
    for(int ii=0;ii<rcount;ii++){int c=rcells[ii]; int k2=0;
      for(int k=cpStart[c];k<cpStart[c+1];k++){int q=cpList[k]; int ok=1; for(int j=0;j<7;j++) if(!inR[PL[q][j]]){ok=0;break;} if(ok)k2++;}
      cnt[c]=k2;
    }
    // kill placements not fully in R
    for(int ii=0;ii<rcount;ii++){int c=rcells[ii]; for(int k=cpStart[c];k<cpStart[c+1];k++){int q=cpList[k]; if(alive[q]){ int ok=1; for(int j=0;j<7;j++) if(!inR[PL[q][j]]){ok=0;break;} if(!ok) alive[q]=0; } } }
    // st: cells not in R keep st as is? we only use st for inR cells. But killPl checks st[d]==0 for cells of q which are all inR.
    /* st for non-R cells: set blocked */
    for(int c=0;c<NC;c++) if(!inR[c]) st[c]=1;
    nodes=0; nodeLim=15000;
    int r=dfs();
    if(iters<15|| (r&&solTop>nremoved)) printf("  dbg it %lld w %d h %d nrem %d holes %d r %d solTop %d nodes %lld\n",iters,w,h,nremoved,holes,r,solTop,nodes);
    if(r && solTop>nremoved){
      applySolution();
      printf("iter %lld improved -> %d pieces (window %d,%d %dx%d rem %d holes %d)\n",iters,curN,x0,y0,w,h,nremoved,holes);
      fflush(stdout);
      writeSol("/work/best2.txt");
      noimp=0;
    } else noimp++;
    if(noimp>200000) break;
  }
  printf("final %d pieces holes %d iters %lld\n",curN,NC-7*curN,iters);
  writeSol("/work/best2.txt");
  return 0;
}
