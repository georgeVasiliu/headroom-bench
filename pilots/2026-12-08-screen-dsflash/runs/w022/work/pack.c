#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 47
#define SZ (N*N)
#define MAXP 40000
static int shapes[8][7][2]; static int nsh=0;
static int pcells[MAXP][7]; static int np=0;
static int *plist[SZ]; static int plcnt[SZ]; static int plcap[SZ];
static unsigned char board[SZ]; /* 0 empty 1 used 2 blocked */
static int cur[MAXP]; static int curn=0;
static int bestsol[MAXP]; static int bestn=0;
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long rnd(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static long long nodes=0, nodelimit=0;
static int stopflag=0;
static void addshape(int s[7][2]){ for(int i=0;i<nsh;i++){int eq=1;for(int j=0;j<7;j++){if(shapes[i][j][0]!=s[j][0]||shapes[i][j][1]!=s[j][1]){eq=0;break;}} if(eq)return;} for(int j=0;j<7;j++){shapes[nsh][j][0]=s[j][0];shapes[nsh][j][1]=s[j][1];} nsh++; }
static void canon(int s[7][2]){for(int a=0;a<7;a++)for(int b=a+1;b<7;b++){if(s[b][1]<s[a][1]||(s[b][1]==s[a][1]&&s[b][0]<s[a][0])){int t0=s[a][0],t1=s[a][1];s[a][0]=s[b][0];s[a][1]=s[b][1];s[b][0]=t0;s[b][1]=t1;}}}
static void buildshapes(){
  int cur0[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  for(int r=0;r<4;r++){
    for(int j=0;j<7;j++){int x=cur0[j][0],y=cur0[j][1]; cur0[j][0]=y; cur0[j][1]=-x;}
    int mnx=99,mny=99; for(int j=0;j<7;j++){if(cur0[j][0]<mnx)mnx=cur0[j][0]; if(cur0[j][1]<mny)mny=cur0[j][1];}
    int s[7][2]; for(int j=0;j<7;j++){s[j][0]=cur0[j][0]-mnx;s[j][1]=cur0[j][1]-mny;}
    canon(s); addshape(s);
    int m[7][2]; for(int j=0;j<7;j++){m[j][0]=-s[j][0];m[j][1]=s[j][1];}
    int mnx2=99,mny2=99; for(int j=0;j<7;j++){if(m[j][0]<mnx2)mnx2=m[j][0]; if(m[j][1]<mny2)mny2=m[j][1];}
    int s2[7][2]; for(int j=0;j<7;j++){s2[j][0]=m[j][0]-mnx2;s2[j][1]=m[j][1]-mny2;}
    canon(s2); addshape(s2);
  }
}
static void buildplacements(){
  for(int i=0;i<SZ;i++){plist[i]=NULL;plcnt[i]=0;plcap[i]=0;}
  for(int s=0;s<nsh;s++)for(int y=0;y<N;y++)for(int x=0;x<N;x++){
    int ok=1; int cells[7];
    for(int j=0;j<7;j++){int xx=x+shapes[s][j][0], yy=y+shapes[s][j][1]; if(xx<0||xx>=N||yy<0||yy>=N){ok=0;break;} cells[j]=yy*N+xx;}
    if(!ok)continue;
    int key=cells[0]; for(int j=1;j<7;j++) if(cells[j]<key)key=cells[j];
    if(np>=MAXP){fprintf(stderr,"MAXP\n");exit(1);}
    for(int j=0;j<7;j++)pcells[np][j]=cells[j];
    if(plcnt[key]>=plcap[key]){plcap[key]=plcap[key]?plcap[key]*2:8; plist[key]=realloc(plist[key],plcap[key]*sizeof(int));}
    plist[key][plcnt[key]++]=np; np++;
  }
}
static void dfs(int hint){
  if(stopflag)return;
  if(nodelimit && nodes>=nodelimit){stopflag=1;return;}
  int c=-1; for(int i=hint;i<SZ;i++) if(board[i]==0){c=i;break;}
  if(c<0){ if(curn>bestn){bestn=curn; memcpy(bestsol,cur,curn*sizeof(int));} return; }
  nodes++;
  int cnt=plcnt[c];
  int start = cnt? (int)(rnd()%(unsigned)cnt):0;
  for(int k=0;k<cnt;k++){
    int p=plist[c][(start+k)%cnt];
    int ok=1; for(int j=0;j<7;j++) if(board[pcells[p][j]]){ok=0;break;}
    if(!ok)continue;
    for(int j=0;j<7;j++) board[pcells[p][j]]=1;
    cur[curn++]=p;
    if(curn>bestn){bestn=curn; memcpy(bestsol,cur,curn*sizeof(int));}
    dfs(c+1);
    curn--;
    for(int j=0;j<7;j++) board[pcells[p][j]]=0;
    if(stopflag)return;
  }
  /* block cell c and continue */
  board[c]=2;
  dfs(c+1);
  board[c]=0;
}
int main(int argc,char**argv){
  buildshapes(); buildplacements();
  fprintf(stderr,"nsh=%d np=%d\n",nsh,np);
  double tlimit=atof(argv[1]);
  nodelimit=atoll(argv[2]);
  clock_t t0=clock();
  long long runs=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlimit)break;
    memset(board,0,SZ); curn=0; nodes=0; stopflag=0;
    dfs(0); runs++;
    if(bestn>=315)break;
  }
  fprintf(stderr,"runs=%lld best=%d\n",runs,bestn);
  FILE*f=fopen("best.txt","w");
  fprintf(f,"%d\n",bestn);
  for(int i=0;i<bestn;i++){int p=bestsol[i]; for(int j=0;j<7;j++){fprintf(f,"%d %d ",pcells[p][j]%N,pcells[p][j]/N);} fprintf(f,"\n");}
  fclose(f);
  return 0;
}
