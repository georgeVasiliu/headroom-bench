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
static int pl[MAXP]; static int pln=0;
static int bestpl[MAXP]; static int bestn=0;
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
int main(int argc,char**argv){
  buildshapes(); buildplacements();
  double tlim=atof(argv[1]);
  if(argc>2) rngs=strtoull(argv[2],0,10)*2654435761ULL+7;
  clock_t t0=clock();
  long long runs=0;
  while(1){
    if((double)(clock()-t0)/CLOCKS_PER_SEC>tlim)break;
    memset(board,0,SZ); pln=0;
    int progress=1;
    while(1){
      progress=0;
      int bestc=-1,bestcnt=1000000,ties=0;
      for(int c=0;c<SZ;c++){
        if(board[c])continue;
        int cnt=0;
        for(int k=0;k<plcnt[c];k++){
          int p=plist[c][k]; int ok=1;
          for(int j=0;j<7;j++) if(board[pcells[p][j]]){ok=0;break;}
          if(ok)cnt++;
        }
        if(cnt==0)continue;
        if(cnt<bestcnt){bestcnt=cnt;bestc=c;ties=1;}
        else if(cnt==bestcnt){ties++; if(rndint(ties)==0)bestc=c;}
      }
      if(bestc<0)break;
      /* choose random fitting placement at bestc */
      int cand[64],nc=0;
      for(int k=0;k<plcnt[bestc]&&nc<64;k++){
        int p=plist[bestc][k]; int ok=1;
        for(int j=0;j<7;j++) if(board[pcells[p][j]]){ok=0;break;}
        if(ok)cand[nc++]=p;
      }
      if(nc==0){board[bestc]=2;continue;}
      int p=cand[rndint(nc)];
      for(int j=0;j<7;j++) board[pcells[p][j]]=1;
      pl[pln++]=p; progress=1;
    }
    runs++;
    if(pln>bestn){bestn=pln; memcpy(bestpl,pl,pln*sizeof(int));
      FILE*f=fopen("g2best.txt","w");
      fprintf(f,"%d\n",bestn);
      for(int i=0;i<bestn;i++){int q=bestpl[i]; for(int j=0;j<7;j++)fprintf(f,"%d %d ",pcells[q][j]%N,pcells[q][j]/N); fprintf(f,"\n");}
      fclose(f);
      fprintf(stderr,"best=%d runs=%lld\n",bestn,runs);
    }
  }
  fprintf(stderr,"final best=%d runs=%lld\n",bestn,runs);
  return 0;
}
