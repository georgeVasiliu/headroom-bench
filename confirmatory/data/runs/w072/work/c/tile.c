#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int W,H;
static unsigned long long grid[64];
static unsigned long long FULL;
typedef struct { int dx[7], dy[7]; } Pat;
static Pat pat[64]; static int npat;
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};

static long long nodes=0, nodeLimit=200000000LL;
static int sol[64][7][2]; static int nsol;
static int found=0;

static int cmp2(const void*a,const void*b){const int*p=a,*q=b; if(p[0]!=q[0])return p[0]-q[0]; return p[1]-q[1];}

void genOris(){
  int cur[7][2], tmp[7][2];
  int seen[8][7][2]; int nseen=0;
  for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    for(int refl=0;refl<2;refl++){
      int c2[7][2];
      for(int i=0;i<7;i++){ int x=cur[i][0], y=cur[i][1]; if(refl) x=-x; c2[i][0]=x;c2[i][1]=y; }
      int mx=1000,my=1000;
      for(int i=0;i<7;i++){ if(c2[i][0]<mx)mx=c2[i][0]; if(c2[i][1]<my)my=c2[i][1]; }
      for(int i=0;i<7;i++){c2[i][0]-=mx;c2[i][1]-=my;}
      qsort(c2,7,sizeof(c2[0]),cmp2);
      int dup=0;
      for(int s=0;s<nseen;s++){ int eq=1; for(int i=0;i<7;i++) if(seen[s][i][0]!=c2[i][0]||seen[s][i][1]!=c2[i][1]){eq=0;break;} if(eq){dup=1;break;} }
      if(!dup){ for(int i=0;i<7;i++){seen[nseen][i][0]=c2[i][0];seen[nseen][i][1]=c2[i][1];} nseen++; }
    }
    // rotate
    for(int i=0;i<7;i++){ tmp[i][0]=cur[i][1]; tmp[i][1]=-cur[i][0]; }
    for(int i=0;i<7;i++){ cur[i][0]=tmp[i][0];cur[i][1]=tmp[i][1]; }
  }
  // build patterns
  npat=0;
  for(int s=0;s<nseen;s++){
    for(int k=0;k<7;k++){
      int ax=seen[s][k][0], ay=seen[s][k][1];
      Pat p; int ok=1;
      for(int i=0;i<7;i++){ p.dx[i]=seen[s][i][0]-ax; p.dy[i]=seen[s][i][1]-ay; }
      // dedupe patterns
      for(int q=0;q<npat;q++){ int eq=1; for(int i=0;i<7;i++) if(pat[q].dx[i]!=p.dx[i]||pat[q].dy[i]!=p.dy[i]){eq=0;break;} if(eq){ok=0;break;} }
      if(ok) pat[npat++]=p;
    }
  }
  fprintf(stderr,"orientations=%d patterns=%d\n",nseen,npat);
}

static int dfs(int depth){
  if(found) return 1;
  if(++nodes>nodeLimit) return 0;
  int y=-1,x=-1;
  for(int yy=0;yy<H;yy++){ if(grid[yy]!=FULL){ y=yy; unsigned long long m=~grid[yy]; x=__builtin_ctzll(m); break; } }
  if(y<0){ nsol=depth; found=1; return 1; }
  for(int p=0;p<npat;p++){
    int ok=1;
    unsigned long long mask[4]={0,0,0,0};
    for(int i=0;i<7;i++){
      int cx=x+pat[p].dx[i], cy=y+pat[p].dy[i];
      if(cx<0||cx>=W||cy<0||cy>=H){ok=0;break;}
      if(grid[cy]>>cx & 1ULL){ok=0;break;}
      mask[0]|=1ULL<<cx; // will use per-row
      (void)mask;
    }
    if(!ok) continue;
    unsigned long long rm[8]={0};
    for(int i=0;i<7;i++){ int cx=x+pat[p].dx[i], cy=y+pat[p].dy[i]; rm[cy-y]|=1ULL<<cx; }
    // apply
    for(int i=0;i<7;i++){ int cx=x+pat[p].dx[i], cy=y+pat[p].dy[i]; grid[cy]|=1ULL<<cx; sol[depth][i][0]=cx; sol[depth][i][1]=cy; }
    if(dfs(depth+1)) return 1;
    for(int i=0;i<7;i++){ int cx=x+pat[p].dx[i], cy=y+pat[p].dy[i]; grid[cy]&=~(1ULL<<cx); }
    if(nodes>nodeLimit) return 0;
  }
  return 0;
}

int main(int argc,char**argv){
  genOris();
  W=atoi(argv[1]); H=atoi(argv[2]);
  FULL=(W>=64)?~0ULL:((1ULL<<W)-1);
  memset(grid,0,sizeof(grid));
  clock_t t0=clock();
  int r=dfs(0);
  fprintf(stderr,"%dx%d area=%d pieces=%d result=%d nodes=%lld time=%.2f\n",W,H,W*H,W*H/7,r,nodes,(double)(clock()-t0)/CLOCKS_PER_SEC);
  if(r){ printf("%d\n",nsol); for(int i=0;i<nsol;i++){ for(int j=0;j<7;j++) printf("%d %d ",sol[i][j][0],sol[i][j][1]); printf("\n"); } }
  return 0;
}
