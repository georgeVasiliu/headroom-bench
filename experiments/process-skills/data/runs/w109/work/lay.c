#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* Layers along y: 8 layers, each layer is the 2D torus C_7 x C_9 (63 positions).
   Build an induced cycle: A_0 (path), A_1..A_6, A_7 must end at start of A_0.
   Constraint: A_y cap A_{y+1} = {c_y}; A_7 cap A_0 = {u}. */
#define P 63
int nbr2[P][4];
int state[P], cnt[P], path[P];
int bestpath[P], bestlen;
long long nodes, budget;
int target;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd64(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
static inline int rndi(int n){return (int)(rnd64()%(unsigned long long)n);}
static double now_s(){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}
static double T0,tlim;

static inline void addv(int v){state[v]=1;for(int j=0;j<4;j++)cnt[nbr2[v][j]]++;}
static inline void remv(int v){state[v]=0;for(int j=0;j<4;j++)cnt[nbr2[v][j]]--;}

void dfs(int depth,int cur){
  if(++nodes>budget)return;
  if(depth>bestlen){bestlen=depth;memcpy(bestpath,path,sizeof(int)*depth);}
  int cand[4],key[4],nc=0;
  for(int i=0;i<4;i++){int v=nbr2[cur][i];if(state[v]==0&&cnt[v]==1)cand[nc++]=v;}
  if(!nc)return;
  for(int i=0;i<nc;i++){int v=cand[i],c=0;for(int j=0;j<4;j++){int w=nbr2[v][j];if(state[w]==0&&cnt[w]==0)c++;}key[i]=c;}
  for(int i=nc-1;i>0;i--){int j=rndi(i+1);int tv=cand[i];cand[i]=cand[j];cand[j]=tv;int tk=key[i];key[i]=key[j];key[j]=tk;}
  for(int i=1;i<nc;i++){int tv=cand[i],tk=key[i],j=i-1;while(j>=0&&key[j]>tk){cand[j+1]=cand[j];key[j+1]=key[j];j--;}cand[j+1]=tv;key[j+1]=tk;}
  for(int i=0;i<nc;i++){
    int v=cand[i];
    if(v==target){ if(depth+1>bestlen){bestlen=depth+1;memcpy(bestpath,path,sizeof(int)*depth);bestpath[depth]=v;} continue; }
    addv(v);path[depth]=v;dfs(depth+1,v);remv(v);
    if(nodes>budget)return;
  }
}

void clear_layer(){for(int i=0;i<P;i++){state[i]=0;cnt[i]=0;}}

/* solve a layer: forbidden set given by forbid[] (1=forbidden), start s, target t (-1 none).
   Returns length; fills out[] with the path. */
int solve_layer(const int*forbid,int s,int t,int *out){
  clear_layer();
  for(int i=0;i<P;i++) if(forbid[i]) state[i]=2;
  state[s]=0; cnt[s]=0;
  /* recompute cnt: since all states are 0/2, cnt all zero */
  for(int i=0;i<P;i++)cnt[i]=0;
  bestlen=0;nodes=0;target=t;
  addv(s);path[0]=s;
  dfs(1,s);
  if(bestlen==0) return 0;
  memcpy(out,bestpath,sizeof(int)*bestlen);
  return bestlen;
}

int main(int argc,char**argv){
  tlim=argc>1?atof(argv[1]):10.0;
  const char*outf=argc>2?argv[2]:"best.txt";
  rs=argc>3?strtoull(argv[3],0,10):88172645463325252ULL;
  budget=argc>4?atoll(argv[4]):50000;
  /* build C_7 x C_9 : pos = x*9+z */
  for(int x=0;x<7;x++)for(int z=0;z<9;z++){
    int v=x*9+z,k=0;
    nbr2[v][k++]=((x+1)%7)*9+z;
    nbr2[v][k++]=((x+6)%7)*9+z;
    nbr2[v][k++]=x*9+((z+1)%9);
    nbr2[v][k++]=x*9+((z+8)%9);
  }
  T0=now_s();
  int bestTot=0; int bestLay[8][P]; int bestLen[8];
  int iters=0;
  while(now_s()-T0<tlim){
    iters++;
    int lay[8][P]; int len[8];
    int forbid[P];
    memset(forbid,0,sizeof(forbid));
    int s0=rndi(P);
    int n0=solve_layer(forbid,s0,-1,lay[0]);
    len[0]=n0;
    int u=lay[0][0]; int cy=lay[0][n0-1];
    int tot=n0; int ok=1;
    for(int y=1;y<=6;y++){
      memset(forbid,0,sizeof(forbid));
      for(int i=0;i<len[y-1];i++) forbid[lay[y-1][i]]=1;
      forbid[cy]=0;
      int n=solve_layer(forbid,cy,-1,lay[y]);
      if(n<=1){ok=0;break;}
      len[y]=n; tot+=n; cy=lay[y][n-1];
    }
    if(!ok)continue;
    memset(forbid,0,sizeof(forbid));
    for(int i=0;i<len[6];i++) forbid[lay[6][i]]=1;
    forbid[cy]=0;
    for(int i=0;i<len[0];i++) forbid[lay[0][i]]=1;
    forbid[u]=0;
    int n7=solve_layer(forbid,cy,u,lay[7]);
    if(n7<=0){continue;}
    len[7]=n7; tot+=n7;
    if(tot>bestTot){
      bestTot=tot; for(int y=0;y<8;y++){bestLen[y]=len[y];memcpy(bestLay[y],lay[y],sizeof(int)*len[y]);}
      printf("t=%.1f cycle=%d\n",now_s()-T0,bestTot);fflush(stdout);
    }
  }
  /* output as path: drop one vertex of the cycle */
  int outlen=0; int outx[600],outy[600],outz[600];
  for(int y=0;y<8;y++)for(int i=0;i<bestLen[y];i++){
    int p=bestLay[y][i]; int x=p/9,z=p%9;
    outx[outlen]=x;outy[outlen]=y;outz[outlen]=z;outlen++;
  }
  FILE*f=fopen(outf,"w");
  /* drop last vertex to break the cycle */
  for(int i=0;i<outlen-1;i++) fprintf(f,"%d %d %d\n",outx[i],outy[i],outz[i]);
  fclose(f);
  printf("FINAL cycle %d -> path %d (iters %d)\n",outlen,outlen-1,iters);
  return 0;
}
