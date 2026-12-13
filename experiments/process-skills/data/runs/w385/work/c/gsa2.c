#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define MAXN 24
typedef unsigned char u8;
static int n;
static u8 L[MAXN][MAXN], pos[MAXN][MAXN];
static u8 LT[MAXN][MAXN], posT[MAXN][MAXN];
static u8 bestL[MAXN][MAXN];
static int bestTot=-1;
static unsigned long long rs;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned)m); }
static inline double rnd01(){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }

static inline int pc(int a,int b){
  const u8*pa=pos[a],*Lb=L[b]; int c=0;
  for(int x=0;x<n;x++){int y=Lb[pa[x]]; if(y>x&&Lb[pa[y]]==x)c++;}
  return c;
}
static inline int pcT(int a,int b){
  const u8*pa=posT[a],*Lb=LT[b]; int c=0;
  for(int x=0;x<n;x++){int y=Lb[pa[x]]; if(y>x&&Lb[pa[y]]==x)c++;}
  return c;
}
static int total(){int t=0;for(int a=0;a<n;a++)for(int b=a+1;b<n;b++)t+=pc(a,b);return t;}
static void fixpos(){for(int r=0;r<n;r++)for(int c=0;c<n;c++){pos[r][L[r][c]]=c;posT[c][L[r][c]]=r;}}

static int visited[MAXN],cycBuf[MAXN],cycOff[MAXN],cycLen[MAXN],ncyc;
static int moveIdx[MAXN],moveLen,moveA,moveB,moveTrans;

static void buildCycles(int a,int b,int trans){
  int cp[MAXN];
  if(!trans){ for(int c=0;c<n;c++)cp[c]=pos[b][L[a][c]]; }
  else { for(int c=0;c<n;c++)cp[c]=posT[b][LT[a][c]]; }
  memset(visited,0,sizeof(int)*n);
  ncyc=0; int off=0;
  for(int c=0;c<n;c++) if(!visited[c]){
     int len=0,x=c;
     while(!visited[x]){visited[x]=1;cycBuf[off+len++]=x;x=cp[x];}
     if(len>=2){cycOff[ncyc]=off;cycLen[ncyc]=len;ncyc++;}
     off+=len;
  }
}
static void doSwapRows(int a,int b,int*cols,int len){
  for(int i=0;i<len;i++){int c=cols[i]; u8 t=L[a][c]; L[a][c]=L[b][c]; L[b][c]=t; LT[c][a]=L[a][c]; LT[c][b]=L[b][c];}
  for(int i=0;i<len;i++){int c=cols[i]; pos[a][L[a][c]]=c; pos[b][L[b][c]]=c; posT[c][L[a][c]]=a; posT[c][L[b][c]]=b;}
}
static void doSwapCols(int a,int b,int*rows,int len){
  for(int i=0;i<len;i++){int r=rows[i]; u8 t=L[r][a]; L[r][a]=L[r][b]; L[r][b]=t; LT[a][r]=L[r][a]; LT[b][r]=L[r][b];}
  for(int i=0;i<len;i++){int r=rows[i]; pos[r][L[r][a]]=a; pos[r][L[r][b]]=b; posT[a][L[r][a]]=r; posT[b][L[r][b]]=r;}
}
static int tryMove(int*done){
  moveTrans=rnd(2);
  int a=rnd(n),b=rnd(n); while(b==a)b=rnd(n);
  moveA=a;moveB=b;
  buildCycles(a,b,moveTrans);
  if(ncyc==0){*done=0;return 0;}
  int k=rnd(ncyc); int o=cycOff[k],len=cycLen[k];
  moveLen=len; for(int i=0;i<len;i++)moveIdx[i]=cycBuf[o+i];
  int oldv[2*MAXN]; int idx=0;
  if(!moveTrans){
    for(int r=0;r<n;r++) if(r!=a&&r!=b) oldv[idx++]=pc(a,r);
    for(int r=0;r<n;r++) if(r!=a&&r!=b) oldv[idx++]=pc(b,r);
  } else {
    for(int r=0;r<n;r++) if(r!=a&&r!=b) oldv[idx++]=pcT(a,r);
    for(int r=0;r<n;r++) if(r!=a&&r!=b) oldv[idx++]=pcT(b,r);
  }
  int oldab = moveTrans? pcT(a,b) : pc(a,b);
  if(!moveTrans) doSwapRows(a,b,moveIdx,len); else doSwapCols(a,b,moveIdx,len);
  int d=0; idx=0;
  if(!moveTrans){
    for(int r=0;r<n;r++) if(r!=a&&r!=b) d+=pc(a,r)-oldv[idx++];
    for(int r=0;r<n;r++) if(r!=a&&r!=b) d+=pc(b,r)-oldv[idx++];
    d+=pc(a,b)-oldab;
  } else {
    for(int r=0;r<n;r++) if(r!=a&&r!=b) d+=pcT(a,r)-oldv[idx++];
    for(int r=0;r<n;r++) if(r!=a&&r!=b) d+=pcT(b,r)-oldv[idx++];
    d+=pcT(a,b)-oldab;
  }
  *done=1; return d;
}
static void undoMove(){
  if(!moveTrans) doSwapRows(moveA,moveB,moveIdx,moveLen); else doSwapCols(moveA,moveB,moveIdx,moveLen);
}
static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<n;i++){for(int j=0;j<n;j++)fprintf(f,j?" %d":"%d",L[i][j]);fprintf(f,"\n");}
  fclose(f);
}
static void initDihedral(){
  int h=n/2;
  for(int a=0;a<n;a++)for(int b=0;b<n;b++){
    int v;
    if(a<h&&b<h) v=(a+b)%h;
    else if(a<h&&b>=h) v=h+(((b-h)-a)%h+h)%h;
    else if(a>=h&&b<h) v=h+(((a-h)+b)%h);
    else v=(((b-h)-(a-h))%h+h)%h;
    L[a][b]=v;
  }
}
static void readFile(const char*fn){
  FILE*f=fopen(fn,"r");
  for(int i=0;i<n;i++)for(int j=0;j<n;j++){int v; if(fscanf(f,"%d",&v)!=1){fprintf(stderr,"read err\n");exit(1);} L[i][j]=v;}
  fclose(f);
}
int main(int argc,char**argv){
  n=atoi(argv[1]); long long iters=atoll(argv[2]); rs=atoll(argv[3]); double T0=atof(argv[4]),T1=atof(argv[5]);
  const char*initf=argv[6]; const char*outf=argv[7];
  int nrestart = argc>8? atoi(argv[8]) : 1;
  if(strcmp(initf,"dihedral")==0) initDihedral(); else readFile(initf);
  fixpos();
  int cur=total();
  printf("start total %d\n",cur);
  bestTot=cur; memcpy(bestL,L,sizeof L);
  long long per = iters/nrestart; if(per<1)per=1;
  for(int rr=0;rr<nrestart;rr++){
    if(rr>0){ memcpy(L,bestL,sizeof L); fixpos(); cur=bestTot;
      int kicks = n*3;
      for(int k=0;k<kicks;k++){int done; tryMove(&done); if(done)cur+=0;}
      cur=total();
    }
    for(long long t=0;t<per;t++){
      double frac=(double)t/(double)per;
      double T=T0*pow(T1/T0,frac);
      int done; int d=tryMove(&done);
      if(!done)continue;
      if(d>=0||rnd01()<exp(d/T)){ cur+=d; if(cur>bestTot){bestTot=cur;memcpy(bestL,L,sizeof L);}
        if((t&0xFFFF)==0){int tt=total(); if(tt!=cur){printf("DRIFT t=%lld cur=%d tot=%d\n",t,cur,tt); return 1;}} }
      else undoMove();
    }
  }
  memcpy(L,bestL,sizeof L); save(outf);
  printf("n=%d best %d\n",n,bestTot);
  return 0;
}
