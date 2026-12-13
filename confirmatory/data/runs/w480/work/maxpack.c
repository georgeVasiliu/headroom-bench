#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)

static const int SH[8][7][2] = {
 {{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}},
 {{0,0},{0,1},{0,2},{0,3},{1,2},{2,2},{2,3}},
 {{0,0},{0,1},{1,1},{2,0},{2,1},{2,2},{2,3}},
 {{0,0},{0,2},{1,0},{1,1},{1,2},{2,0},{3,0}},
 {{0,0},{0,2},{1,0},{1,1},{1,2},{2,2},{3,2}},
 {{0,0},{1,0},{2,0},{2,1},{2,2},{3,0},{3,2}},
 {{0,2},{0,3},{1,2},{2,0},{2,1},{2,2},{2,3}},
 {{0,2},{1,2},{2,0},{2,1},{2,2},{3,0},{3,2}}
};

static int pl[17000][7];
static int npl;
static int covStart[NC+1];
static int covList[130000];

static int board[NC];
static int npc;
static unsigned char freec[NC];
static int stk[400], beststk[400], sp, bestn;
static long long nodes, nodelimit;
static int pruned;
static int bestBoard[NC]; static int bestScore=-1;

static unsigned long long rng=88172645463325252ULL;
static unsigned long long xr(void){ rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; return rng;}
static int rnd(int n){ return (int)(xr()%(unsigned)n); }

static void build(void){
  npl=0;
  for(int si=0;si<8;si++){
    int mx=0,my=0;
    for(int k=0;k<7;k++){ if(SH[si][k][0]>mx)mx=SH[si][k][0]; if(SH[si][k][1]>my)my=SH[si][k][1]; }
    for(int oy=0;oy+my<N;oy++) for(int ox=0;ox+mx<N;ox++){
      int cells[7];
      for(int k=0;k<7;k++) cells[k]=(oy+SH[si][k][1])*N+(ox+SH[si][k][0]);
      for(int k=0;k<7;k++) pl[npl][k]=cells[k];
      npl++;
    }
  }
  for(int i=0;i<=NC;i++) covStart[i]=0;
  for(int p=0;p<npl;p++) for(int k=0;k<7;k++) covStart[pl[p][k]+1]++;
  for(int i=0;i<NC;i++) covStart[i+1]+=covStart[i];
  int *fill=malloc(sizeof(int)*(NC+1));
  memcpy(fill,covStart,sizeof(int)*(NC+1));
  for(int p=0;p<npl;p++) for(int k=0;k<7;k++) covList[fill[pl[p][k]]++]=p;
  free(fill);
}

static void dfs(int pos){
  if(nodes>nodelimit){pruned=1;return;}
  nodes++;
  while(pos<NC && freec[pos]) pos++;
  if(pos>=NC){ if(sp>bestn){bestn=sp;memcpy(beststk,stk,sp*sizeof(int));} return; }
  int c=pos;
  int s=covStart[c], e=covStart[c+1], n=e-s;
  int off=(n>1)?rnd(n):0;
  for(int t=0;t<n;t++){
    int p=covList[s+(t+off)%n];
    int ok=1;
    for(int k=0;k<7;k++) if(freec[pl[p][k]]){ok=0;break;}
    if(ok){
      for(int k=0;k<7;k++) freec[pl[p][k]]=1;
      stk[sp++]=p;
      dfs(pos);
      sp--;
      for(int k=0;k<7;k++) freec[pl[p][k]]=0;
      if(pruned) return;
    }
  }
  if(sp>bestn){bestn=sp;memcpy(beststk,stk,sp*sizeof(int));}
}

static void saveSol(const char*path){
  FILE*f=fopen(path,"w");
  if(!f) return;
  char seen[17000]; memset(seen,0,sizeof(seen));
  for(int i=0;i<NC;i++){
    int v=board[i];
    if(v && !seen[v]){ seen[v]=1; int p=v-1;
      for(int k=0;k<7;k++){ int c=pl[p][k]; fprintf(f,"%d %d ",c%N,c/N);} fprintf(f,"\n"); }
  }
  fclose(f);
}

int main(int argc,char**argv){
  double TL=(argc>1)?atof(argv[1]):10.0;
  long long L=(argc>2)?atoll(argv[2]):200000;
  if(argc>3) rng=0x9E3779B97F4A7C15ULL*(unsigned long long)atoi(argv[3])+7;
  build();
  memset(board,0,sizeof(board)); npc=0;
  double t0=(double)clock()/CLOCKS_PER_SEC;
  long long restarts=0;
  while(1){
    double el=(double)clock()/CLOCKS_PER_SEC-t0;
    if(el>TL) break;
    restarts++;
    memset(freec,0,sizeof(freec));
    nodes=0; pruned=0; sp=0; bestn=0; nodelimit=L;
    dfs(0);
    if(bestn>bestScore){
      bestScore=bestn;
      memset(board,0,sizeof(board));
      for(int k=0;k<bestn;k++){ int p=beststk[k]; for(int j=0;j<7;j++) board[pl[p][j]]=p+1; }
      saveSol("/work/solution.txt");
      printf("t=%.1f restart=%lld score=%d\n",el,restarts,bestScore); fflush(stdout);
    }
  }
  printf("BEST %d restarts=%lld\n",bestScore,restarts);
  return 0;
}
