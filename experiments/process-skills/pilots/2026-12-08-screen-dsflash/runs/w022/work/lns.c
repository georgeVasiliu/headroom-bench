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
static unsigned char board[SZ];
static int pl[MAXP]; static int pln=0; static int remlist[MAXP];   /* placed placement ids */
static int cover[SZ];                    /* index into pl, or -1 */
static int stamp[SZ]; static int curstamp=0;
static unsigned long long rngs=88172645463325252ULL;
static inline unsigned long long rnd(){rngs^=rngs<<13;rngs^=rngs>>7;rngs^=rngs<<17;return rngs;}
static inline int rndint(int n){return (int)(rnd()%(unsigned)n);}
static void canon(int s[7][2]){for(int a=0;a<7;a++)for(int b=a+1;b<7;b++){if(s[b][1]<s[a][1]||(s[b][1]==s[a][1]&&s[b][0]<s[a][0])){int t0=s[a][0],t1=s[a][1];s[a][0]=s[b][0];s[a][1]=s[b][1];s[b][0]=t0;s[b][1]=t1;}}}
static void addshape(int s[7][2]){ for(int i=0;i<nsh;i++){int eq=1;for(int j=0;j<7;j++){if(shapes[i][j][0]!=s[j][0]||shapes[i][j][1]!=s[j][1]){eq=0;break;}} if(eq)return;} for(int j=0;j<7;j++){shapes[nsh][j][0]=s[j][0];shapes[nsh][j][1]=s[j][1];} nsh++; }
static void buildshapes(){
  int c0[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  for(int r=0;r<4;r++){
    for(int j=0;j<7;j++){int x=c0[j][0],y=c0[j][1]; c0[j][0]=y; c0[j][1]=-x;}
    int mnx=99,mny=99; for(int j=0;j<7;j++){if(c0[j][0]<mnx)mnx=c0[j][0]; if(c0[j][1]<mny)mny=c0[j][1];}
    int s[7][2]; for(int j=0;j<7;j++){s[j][0]=c0[j][0]-mnx;s[j][1]=c0[j][1]-mny;}
    canon(s); addshape(s);
    int m[7][2]; for(int j=0;j<7;j++){m[j][0]=-s[j][0];m[j][1]=s[j][1];}
    int ax=99,ay=99; for(int j=0;j<7;j++){if(m[j][0]<ax)ax=m[j][0]; if(m[j][1]<ay)ay=m[j][1];}
    int s2[7][2]; for(int j=0;j<7;j++){s2[j][0]=m[j][0]-ax;s2[j][1]=m[j][1]-ay;}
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
    for(int j=0;j<7;j++)pcells[np][j]=cells[j];
    if(plcnt[key]>=plcap[key]){plcap[key]=plcap[key]?plcap[key]*2:8; plist[key]=realloc(plist[key],plcap[key]*sizeof(int));}
    plist[key][plcnt[key]++]=np; np++;
  }
}
/* ---- region fill ---- */
static int reg[SZ]; static int regn=0;
static int rcur[MAXP]; static int rbest[MAXP]; static int rbestn=0; static int rcurn=0;
static long long nodes=0, nodelimit=0; static int stopflag=0;
static int order[SZ]; /* region cells sorted */
static void dfs(int hint){
  if(stopflag)return;
  if(nodes>=nodelimit){stopflag=1;return;}
  int c=-1;
  for(int i=hint;i<regn;i++){int cc=order[i]; if(board[cc]==0){c=cc;break;}}
  if(c<0){ if(rcurn>rbestn){rbestn=rcurn; memcpy(rbest,rcur,rcurn*sizeof(int));} return; }
  nodes++;
  int cnt=plcnt[c]; int start=cnt?rndint(cnt):0;
  for(int k=0;k<cnt;k++){
    int p=plist[c][(start+k)%cnt];
    int ok=1;
    for(int j=0;j<7;j++){int cc=pcells[p][j]; if(board[cc]||stamp[cc]!=curstamp){ok=0;break;}}
    if(!ok)continue;
    for(int j=0;j<7;j++) board[pcells[p][j]]=1;
    rcur[rcurn++]=p;
    if(rcurn>rbestn){rbestn=rcurn; memcpy(rbest,rcur,rcurn*sizeof(int));}
    dfs(hint);
    rcurn--;
    for(int j=0;j<7;j++) board[pcells[p][j]]=0;
    if(stopflag)return;
  }
  board[c]=2; dfs(hint); board[c]=0;
}
static void place_piece(int p){
  for(int j=0;j<7;j++){board[pcells[p][j]]=1; cover[pcells[p][j]]=pln;}
  pl[pln++]=p;
}
static void remove_at(int i){
  int p=pl[i];
  for(int j=0;j<7;j++){board[pcells[p][j]]=0; cover[pcells[p][j]]=-1;}
  pl[i]=pl[--pln];
  if(i<pln){int q=pl[i]; for(int j=0;j<7;j++) cover[pcells[q][j]]=i;}
}
static void greedy_fill(){
  /* simple randomized greedy from empty board */
  memset(board,0,SZ); pln=0;
  for(int i=0;i<SZ;i++)cover[i]=-1;
  for(int i=0;i<SZ;i++){
    if(board[i])continue;
    int cnt=plcnt[i]; if(!cnt)continue;
    int start=rndint(cnt);
    for(int k=0;k<cnt;k++){
      int p=plist[i][(start+k)%cnt];
      int ok=1; for(int j=0;j<7;j++) if(board[pcells[p][j]]){ok=0;break;}
      if(ok){place_piece(p);break;}
    }
  }
}
int main(int argc,char**argv){
  buildshapes(); buildplacements();
  double tlimit=atof(argv[1]); nodelimit=atoll(argv[2]);
  if(argc>3) rngs=strtoull(argv[3],0,10)*2654435761ULL+12345;
  clock_t t0=clock();

  greedy_fill();
  int best=pln; int bestpl[MAXP]; memcpy(bestpl,pl,pln*sizeof(int));
  long long iters=0, acc=0;
  while(1){
    double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
    if(el>tlimit)break;
    /* choose window */
    int w=6+rndint(12), h=6+rndint(12);
    int x0=rndint(N-w+1), y0=rndint(N-h+1);
    /* collect pieces intersecting window */
    curstamp++; regn=0;
    int removed=0;
    for(int y=y0;y<y0+h;y++)for(int x=x0;x<x0+w;x++){
      int c=y*N+x;
      if(stamp[c]!=curstamp){stamp[c]=curstamp; reg[regn++]=c;}
    }
    /* remove pieces covering window cells */
    for(int y=y0;y<y0+h;y++)for(int x=x0;x<x0+w;x++){
      int c=y*N+x;
      while(cover[c]>=0){
        int idx=cover[c]; int p=pl[idx];
        for(int j=0;j<7;j++){
          int cc=pcells[p][j];
          if(stamp[cc]!=curstamp){stamp[cc]=curstamp; reg[regn++]=cc;}
        }
        remlist[removed]=p; remove_at(idx); removed++;
      }
    }
    if(removed==0)continue;
    int oldcnt=removed;
    for(int i=0;i<regn;i++)order[i]=reg[i];
    for(int i=1;i<regn;i++){int v=order[i],j=i-1;while(j>=0&&order[j]>v){order[j+1]=order[j];j--;}order[j+1]=v;}
    nodes=0; stopflag=0; rcurn=0; rbestn=0;
    dfs(0);
    iters++;
    if(rbestn>=oldcnt){
      for(int i=0;i<rbestn;i++) place_piece(rbest[i]);
      if(pln>best){best=pln; memcpy(bestpl,pl,pln*sizeof(int)); acc++;}
    } else {
      for(int i=0;i<removed;i++) place_piece(remlist[i]);
    }
  }
  fprintf(stderr,"best=%d iters=%lld\n",best,iters);
  FILE*f=fopen("best.txt","w");
  fprintf(f,"%d\n",best);
  for(int i=0;i<best;i++){int p=bestpl[i]; for(int j=0;j<7;j++)fprintf(f,"%d %d ",pcells[p][j]%N,pcells[p][j]/N); fprintf(f,"\n");}
  fclose(f);
  return 0;
}
