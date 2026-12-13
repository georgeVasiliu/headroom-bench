#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NN (N*N)
#define MAXP 30000

int SHP[8][7][2]; int nsh=0;
int pcells[MAXP][7]; int pn=0;
int pstart[NN+1]; int plist[MAXP];
int board[NN];
int path[400]; int pathlen;
int bestcnt=0; int bestpath[400]; int bestlen=0;
long long nodes=0, nodelim=0;
unsigned long long rngstate;

static inline unsigned long long rnd64(){ rngstate^=rngstate<<13; rngstate^=rngstate>>7; rngstate^=rngstate<<17; return rngstate; }

int dfs(int pos,int pieces,int holes){
  if(nodes>nodelim) return -2;
  while(pos<NN && board[pos]) pos++;
  if(pos==NN){ return holes==4?1:0; }

  nodes++;
  if(pieces>bestcnt){ bestcnt=pieces; memcpy(bestpath,path,pieces*sizeof(int)); bestlen=pieces; }
  int s=pstart[pos], e=pstart[pos+1];
  int k=e-s;
  int st=(int)(rnd64()% (unsigned long long)k);
  for(int ii=0;ii<k;ii++){
    int pi=plist[s+(ii+st)%k];
    int *c=pcells[pi];
    int ok=1;
    for(int j=0;j<7;j++) if(board[c[j]]){ok=0;break;}
    if(!ok) continue;
    for(int j=0;j<7;j++) board[c[j]]=1;
    path[pathlen++]=pi;
    int r=dfs(pos,pieces+1,holes);
    if(r!=0) return r;
    pathlen--;
    for(int j=0;j<7;j++) board[c[j]]=0;
  }
  if(holes<4){
    board[pos]=1;
    int r=dfs(pos+1,pieces,holes+1);
    if(r!=0) return r;
    board[pos]=0;
  }
  return 0;
}

void normshape(int c[7][2]){
  int mx=999,my=999;
  for(int i=0;i<7;i++){ if(c[i][0]<mx)mx=c[i][0]; if(c[i][1]<my)my=c[i][1]; }
  for(int i=0;i<7;i++){ c[i][0]-=mx; c[i][1]-=my; }
  // sort
  for(int i=0;i<7;i++) for(int j=i+1;j<7;j++)
    if(c[j][0]<c[i][0]||(c[j][0]==c[i][0]&&c[j][1]<c[i][1])){int t=c[i][0];c[i][0]=c[j][0];c[j][0]=t;t=c[i][1];c[i][1]=c[j][1];c[j][1]=t;}
}
int eqs(int a[7][2],int b[7][2]){ for(int i=0;i<7;i++) if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1]) return 0; return 1; }

void build(){
  int cur[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cand[16][7][2]; int nc=0;
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){ int x=cur[i][0],y=cur[i][1]; cur[i][0]=y; cur[i][1]=-x; }
    int t[7][2];
    for(int i=0;i<7;i++){t[i][0]=cur[i][0];t[i][1]=cur[i][1];}
    normshape(t);
    int dup=0; for(int i=0;i<nc;i++) if(eqs(cand[i],t))dup=1;
    if(!dup){ memcpy(cand[nc],t,sizeof t); nc++; }
    int u[7][2];
    for(int i=0;i<7;i++){u[i][0]=-cur[i][0];u[i][1]=cur[i][1];}
    normshape(u);
    dup=0; for(int i=0;i<nc;i++) if(eqs(cand[i],u))dup=1;
    if(!dup){ memcpy(cand[nc],u,sizeof u); nc++; }
  }
  nsh=nc;
  // generate placements
  int tmpmin[MAXP];
  pn=0;
  for(int s=0;s<nsh;s++){
    int w=0,h=0;
    for(int i=0;i<7;i++){ if(cand[s][i][0]+1>w)w=cand[s][i][0]+1; if(cand[s][i][1]+1>h)h=cand[s][i][1]+1; }
    for(int ox=0;ox+w<=N;ox++) for(int oy=0;oy+h<=N;oy++){
      int mn=NN;
      for(int i=0;i<7;i++){ int x=ox+cand[s][i][0], y=oy+cand[s][i][1]; int id=y*N+x; pcells[pn][i]=id; if(id<mn)mn=id; }
      tmpmin[pn]=mn; pn++;
    }
  }
  // sort by min
  for(int i=1;i<pn;i++){ int j=i; while(j>0&&tmpmin[j-1]>tmpmin[j]){ int t=tmpmin[j];tmpmin[j]=tmpmin[j-1];tmpmin[j-1]=t; int tmp[7]; memcpy(tmp,pcells[j],sizeof tmp); memcpy(pcells[j],pcells[j-1],sizeof tmp); memcpy(pcells[j-1],tmp,sizeof tmp); j--; } }
  int idx=0;
  for(int c=0;c<=NN;c++){ pstart[c]=idx; while(idx<pn&&tmpmin[idx]==c){ plist[idx]=idx; idx++; } }
}

int main(int argc,char**argv){
  build();
  fprintf(stderr,"placements %d shapes %d\n",pn,nsh);
  long long totalnodes=0;
  double timelim = argc>1?atof(argv[1]):30.0;
  clock_t t0=clock();
  int seed=argc>2?atoi(argv[2]):12345;
  int found=0;
  for(int restart=0; ; restart++){
    rngstate = (unsigned long long)(seed*1000003ULL + restart*7919ULL + 1);
    memset(board,0,sizeof board); pathlen=0;
    nodelim = totalnodes + 3000000;
    int r=dfs(0,0,0);
    totalnodes = nodes;
    if(r==1){ found=1; fprintf(stderr,"SOLVED restart %d nodes %lld\n",restart,totalnodes); break; }
    if(r==-2){}
    else if(restart%1000==0) fprintf(stderr,"restart %d exhausted nodes %lld best %d\n",restart,totalnodes,bestcnt);
    if((double)(clock()-t0)/CLOCKS_PER_SEC > timelim){ fprintf(stderr,"time up, best %d\n",bestcnt); break; }
  }
  // output best
  FILE*f=fopen("best.txt","w");
  for(int i=0;i<bestlen;i++){
    int* c=pcells[bestpath[i]];
    for(int j=0;j<7;j++){ fprintf(f,"%d %d ", c[j]%N, c[j]/N); }
    fprintf(f,"\n");
  }
  fclose(f);
  fprintf(stderr,"wrote best %d pieces\n",bestlen);
  return 0;
}
