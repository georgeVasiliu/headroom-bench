#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>

#define W 47
#define H 5
typedef uint64_t u64;
#define FULLM ((1ULL<<W)-1)

static int NO; static int off[8][7][2];
static u64 board[H], blocked[H];
static int placed, best;
static long nodes, nodelimit;
static int bestSol[64][8]; /* shape, ox, oy */
static int curSol[64][8];
static int budget; static int target=99;

static void gen_orient(void){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  static int seen[8][7][2]; int cnt=0;
  for(int r=0;r<4;r++) for(int m=0;m<2;m++){
    int c[7][2];
    for(int i=0;i<7;i++){
      int x=base[i][0], y=base[i][1];
      for(int k=0;k<r;k++){int t=x; x=y; y=-t;}
      if(m) x=-x;
      c[i][0]=x; c[i][1]=y;
    }
    int mx=1000,my=1000;
    for(int i=0;i<7;i++){ if(c[i][0]<mx)mx=c[i][0]; if(c[i][1]<my)my=c[i][1];}
    for(int i=0;i<7;i++){c[i][0]-=mx;c[i][1]-=my;}
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){
      if(c[j][1]<c[i][1]||(c[j][1]==c[i][1]&&c[j][0]<c[i][0])){int t0=c[i][0],t1=c[i][1];c[i][0]=c[j][0];c[i][1]=c[j][1];c[j][0]=t0;c[j][1]=t1;}
    }
    int dup=0;
    for(int k=0;k<cnt;k++){int eq=1;for(int i=0;i<7;i++)if(seen[k][i][0]!=c[i][0]||seen[k][i][1]!=c[i][1]){eq=0;break;} if(eq){dup=1;break;}}
    if(!dup){ for(int i=0;i<7;i++){seen[cnt][i][0]=c[i][0];seen[cnt][i][1]=c[i][1];} cnt++;}
  }
  NO=cnt; memcpy(off,seen,sizeof(int)*8*7*2);
}

static int freecount(void){
  int f=0;
  for(int y=0;y<H;y++) f+=__builtin_popcountll((~(board[y]|blocked[y]))&FULLM);
  return f;
}

static int dfs(int holes){
  nodes++;
  if(nodes>nodelimit) return -1;
  if(best>=target) return -1;
  int y=-1,x=-1;
  for(int yy=0;yy<H;yy++){
    u64 fr=(~(board[yy]|blocked[yy]))&FULLM;
    if(fr){ y=yy; x=__builtin_ctzll(fr); break; }
  }
  if(y<0){
    if(placed>best){ best=placed; memcpy(bestSol,curSol,sizeof(int)*64*8); }
    return 0;
  }
  int fc=freecount();
  if(placed+fc/7<=best) return 0;
  /* try placements covering (x,y) */
  for(int s=0;s<NO;s++) for(int i=0;i<7;i++){
    int ox=x-off[s][i][0], oy=y-off[s][i][1];
    int ok=1;
    for(int k=0;k<7;k++){
      int px=ox+off[s][k][0], py=oy+off[s][k][1];
      if(px<0||px>=W||py<0||py>=H){ok=0;break;}
      if((board[py]|blocked[py])>>px&1){ok=0;break;}
    }
    if(!ok) continue;
    for(int k=0;k<7;k++) board[oy+off[s][k][1]] |= 1ULL<<(ox+off[s][k][0]);
    curSol[placed][0]=s;curSol[placed][1]=ox;curSol[placed][2]=oy;
    placed++;
    int r=dfs(holes);
    placed--;
    for(int k=0;k<7;k++) board[oy+off[s][k][1]] &= ~(1ULL<<(ox+off[s][k][0]));
    if(r<0) return -1;
  }
  if(holes<budget){
    blocked[y]|=1ULL<<x;
    int r=dfs(holes+1);
    blocked[y]&=~(1ULL<<x);
    if(r<0) return -1;
  }
  return 0;
}

int main(int argc,char**argv){
  gen_orient();
  budget = argc>1?atoi(argv[1]):4;
  if(argc>4) target=atoi(argv[4]);
  nodelimit = argc>2?atol(argv[2]):2000000000L;
  memset(board,0,sizeof(board)); memset(blocked,0,sizeof(blocked));
  placed=0; best=-1; nodes=0;
  clock_t t0=clock();
  int r=dfs(0);
  double el=(double)(clock()-t0)/CLOCKS_PER_SEC;
  fprintf(stderr,"done r=%d nodes=%ld best=%d time=%.1f\n",r,nodes,best,el);
  FILE*f=fopen(argv[3]?argv[3]:"/work/strip.txt","w");
  for(int p=0;p<best;p++){
    int s=bestSol[p][0],ox=bestSol[p][1],oy=bestSol[p][2];
    for(int k=0;k<7;k++) fprintf(f,"%d %d ",ox+off[s][k][0],oy+off[s][k][1]);
    fprintf(f,"\n");
  }
  fclose(f);
  return 0;
}
