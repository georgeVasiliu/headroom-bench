#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#define N 20
typedef unsigned char u8;
static u8 L[N][N], pos[N][N];
static u8 bestL[N][N];
static int bestTot=-1;
static unsigned long long rs;
static inline unsigned long long xr(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rnd(int m){ return (int)(xr()%(unsigned)m); }
static inline double rnd01(){ return (double)(xr()>>11)*(1.0/9007199254740992.0); }

static inline int pc(int a,int b){
  const u8*pa=pos[a],*Lb=L[b]; int c=0;
  for(int x=0;x<N;x++){int y=Lb[pa[x]]; if(y>x&&Lb[pa[y]]==x)c++;}
  return c;
}
static int total(){int t=0;for(int a=0;a<N;a++)for(int b=a+1;b<N;b++)t+=pc(a,b);return t;}

static int visited[N],cycBuf[N],cycOff[N],cycLen[N],ncyc;
static int moveCols[N],moveLen;
static int rowMode=1;

static void buildCycles(int r1,int r2){
  int cp[N];
  for(int c=0;c<N;c++)cp[c]=pos[r2][L[r1][c]];
  memset(visited,0,sizeof(visited));
  ncyc=0; int off=0;
  for(int c=0;c<N;c++) if(!visited[c]){
     int len=0,x=c;
     while(!visited[x]){visited[x]=1;cycBuf[off+len++]=x;x=cp[x];}
     if(len>=3){cycOff[ncyc]=off;cycLen[ncyc]=len;ncyc++;}
     off+=len;
  }
}
static void swapOn(int r1,int r2,int*cols,int len){
  for(int i=0;i<len;i++){int c=cols[i]; u8 t=L[r1][c]; L[r1][c]=L[r2][c]; L[r2][c]=t;}
  for(int i=0;i<len;i++){int c=cols[i]; pos[r1][L[r1][c]]=c; pos[r2][L[r2][c]]=c;}
}
// returns delta, applies move if made; done=1
static int tryMove(int*done){
  int r1=rnd(N),r2=rnd(N);
  while(r2==r1) r2=rnd(N);
  buildCycles(r1,r2);
  if(ncyc==0){*done=0;return 0;}
  int k=rnd(ncyc); int o=cycOff[k],len=cycLen[k];
  moveLen=len; for(int i=0;i<len;i++)moveCols[i]=cycBuf[o+i];
  int oldv[2*N]; int idx=0;
  for(int r=0;r<N;r++) if(r!=r1&&r!=r2) oldv[idx++]=pc(r1,r);
  for(int r=0;r<N;r++) if(r!=r1&&r!=r2) oldv[idx++]=pc(r2,r);
  int old12=pc(r1,r2);
  swapOn(r1,r2,moveCols,len);
  int d=0; idx=0;
  for(int r=0;r<N;r++) if(r!=r1&&r!=r2) d+=pc(r1,r)-oldv[idx++];
  for(int r=0;r<N;r++) if(r!=r1&&r!=r2) d+=pc(r2,r)-oldv[idx++];
  d+=pc(r1,r2)-old12;
  // store r1,r2 for undo
  static int s1,s2; s1=r1;s2=r2;
  *done=1;
  // stash in globals
  extern int g_r1,g_r2; g_r1=r1;g_r2=r2;
  return d;
}
int g_r1,g_r2;
static void undoMove(){ swapOn(g_r1,g_r2,moveCols,moveLen); }

static void save(const char*fn){
  FILE*f=fopen(fn,"w");
  for(int i=0;i<N;i++){for(int j=0;j<N;j++)fprintf(f,j?" %d":"%d",L[i][j]);fprintf(f,"\n");}
  fclose(f);
}
static void initDihedral(){
  // 0..9 = r^i, 10..19 = s r^(i-10)
  for(int a=0;a<N;a++)for(int b=0;b<N;b++){
    int v;
    if(a<10&&b<10) v=(a+b)%10;
    else if(a<10&&b>=10) v=10+(((b-10)-a)%10+10)%10;
    else if(a>=10&&b<10) v=10+(((a-10)+b)%10);
    else v=(((b-10)-(a-10))%10+10)%10;
    L[a][b]=v;
  }
}
static void readFile(const char*fn){
  FILE*f=fopen(fn,"r");
  for(int i=0;i<N;i++)for(int j=0;j<N;j++){int v; if(fscanf(f,"%d",&v)!=1){fprintf(stderr,"read err\n");exit(1);} L[i][j]=v;}
  fclose(f);
}
static void fixpos(){ for(int r=0;r<N;r++)for(int c=0;c<N;c++)pos[r][L[r][c]]=c; }

int main(int argc,char**argv){
  long long iters=atoll(argv[1]); rs=atoll(argv[2]); double T0=atof(argv[3]),T1=atof(argv[4]);
  const char*initf=argv[5]; const char*outf=argv[6];
  int restart = argc>7? atoi(argv[7]) : 0;
  if(strcmp(initf,"dihedral")==0) initDihedral(); else readFile(initf);
  fixpos();
  int cur=total();
  bestTot=cur; memcpy(bestL,L,sizeof L); save(outf);
  long long stuck=0;
  for(long long t=0;t<iters;t++){
    double frac=(double)t/(double)iters;
    double T=T0*pow(T1/T0,frac);
    int done; int d=tryMove(&done);
    if(!done){continue;}
    if(d>=0||rnd01()<exp(d/T)){ cur+=d; if(cur>bestTot){bestTot=cur;memcpy(bestL,L,sizeof L); if((bestTot%10==0)) {save(outf);} } }
    else undoMove();
    if(restart && (t% (iters/20+1) ==0) && t>0){ /* reheat from best */ memcpy(L,bestL,sizeof L); fixpos(); cur=bestTot; }
  }
  memcpy(L,bestL,sizeof L); save(outf);
  printf("best %d\n",bestTot);
  return 0;
}
