#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int W,H,K;
static unsigned long long grid[64], blocked[64], FULL;
typedef struct { int dx[7], dy[7]; } Pat;
static Pat pat[64]; static int npat;
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int cmp2(const void*a,const void*b){const int*p=a,*q=b; if(p[0]!=q[0])return p[0]-q[0]; return p[1]-q[1];}
static unsigned long long rs=123456789ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
void genPat(){
  int cur2[7][2], tmp[7][2]; int seen[8][7][2]; int nseen=0;
  for(int i=0;i<7;i++){cur2[i][0]=base[i][0];cur2[i][1]=base[i][1];}
  for(int r=0;r<4;r++){
    for(int refl=0;refl<2;refl++){
      int c2[7][2];
      for(int i=0;i<7;i++){ int x=cur2[i][0], y=cur2[i][1]; if(refl) x=-x; c2[i][0]=x;c2[i][1]=y; }
      int mx=1000,my=1000;
      for(int i=0;i<7;i++){ if(c2[i][0]<mx)mx=c2[i][0]; if(c2[i][1]<my)my=c2[i][1]; }
      for(int i=0;i<7;i++){c2[i][0]-=mx;c2[i][1]-=my;}
      qsort(c2,7,sizeof(c2[0]),cmp2);
      int dup=0;
      for(int s=0;s<nseen;s++){ int eq=1; for(int i=0;i<7;i++) if(seen[s][i][0]!=c2[i][0]||seen[s][i][1]!=c2[i][1]){eq=0;break;} if(eq){dup=1;break;} }
      if(!dup){ for(int i=0;i<7;i++){seen[nseen][i][0]=c2[i][0];seen[nseen][i][1]=c2[i][1];} nseen++; }
    }
    for(int i=0;i<7;i++){ tmp[i][0]=cur2[i][1]; tmp[i][1]=-cur2[i][0]; }
    for(int i=0;i<7;i++){ cur2[i][0]=tmp[i][0];cur2[i][1]=tmp[i][1]; }
  }
  npat=0;
  for(int s=0;s<nseen;s++) for(int k=0;k<7;k++){
      int ax=seen[s][k][0], ay=seen[s][k][1]; Pat p; int ok=1;
      for(int i=0;i<7;i++){ p.dx[i]=seen[s][i][0]-ax; p.dy[i]=seen[s][i][1]-ay; }
      for(int q=0;q<npat;q++){ int eq=1; for(int i=0;i<7;i++) if(pat[q].dx[i]!=p.dx[i]||pat[q].dy[i]!=p.dy[i]){eq=0;break;} if(eq){ok=0;break;} }
      if(ok) pat[npat++]=p;
  }
}
static int sol[400][14]; static int nsol; static int bestPieces=-1, bestHoles=0; static int bestSol[400][14]; static int nbestSol;
static long long nodes, nodeLimit; static int foundFlag=0; static int curHoles;

static int dfs(int depth){
  if(++nodes>nodeLimit) return 0;
  int y=-1,x=-1;
  for(int yy=0;yy<H;yy++){ unsigned long long m=~(grid[yy]|blocked[yy]); if(m&FULL){ y=yy; x=__builtin_ctzll(m); break; } }
  if(y<0){
    if(depth>bestPieces || (depth==bestPieces && curHoles<bestHoles)){ bestPieces=depth; bestHoles=curHoles; nbestSol=depth; memcpy(bestSol,sol,sizeof(sol[0])*depth); }
    return 0;
  }
  int order[64],no=0;
  for(int p=0;p<npat;p++){
    int ok=1;
    for(int i=0;i<7;i++){ int cx=x+pat[p].dx[i], cy=y+pat[p].dy[i];
      if((unsigned)cx>=(unsigned)W||(unsigned)cy>=(unsigned)H){ok=0;break;}
      if((grid[cy]|blocked[cy])>>cx&1ULL){ok=0;break;} }
    if(ok) order[no++]=p;
  }
  for(int i=no-1;i>0;i--){int j=(int)(rnd()%(i+1)); int t=order[i];order[i]=order[j];order[j]=t;}
  for(int k=0;k<no;k++){
    int p=order[k];
    for(int i=0;i<7;i++){ int cx=x+pat[p].dx[i], cy=y+pat[p].dy[i]; grid[cy]|=1ULL<<cx; sol[depth][2*i]=cx; sol[depth][2*i+1]=cy; }
    dfs(depth+1);
    for(int i=0;i<7;i++){ int cx=x+pat[p].dx[i], cy=y+pat[p].dy[i]; grid[cy]&=~(1ULL<<cx); }
    if(nodes>nodeLimit) return 0;
  }
  if(curHoles<K){
    curHoles++; blocked[y]|=1ULL<<x;
    dfs(depth);
    blocked[y]&=~(1ULL<<x); curHoles--;
  }
  return 0;
}
int main(int argc,char**argv){
  genPat();
  W=atoi(argv[1]);H=atoi(argv[2]);K=atoi(argv[3]);nodeLimit=atoll(argv[4]); rs^=(unsigned long long)atoll(argv[5])*2654435761ULL;
  FULL=(W>=64)?~0ULL:((1ULL<<W)-1);
  memset(grid,0,sizeof(grid)); memset(blocked,0,sizeof(blocked));
  bestPieces=-1; bestHoles=0; nodes=0; curHoles=0;
  clock_t t0=clock();
  dfs(0);
  printf("%dx%d K=%d: best pieces=%d holes=%d nodes=%lld time=%.2f\n",W,H,K,bestPieces,bestHoles,nodes,(double)(clock()-t0)/CLOCKS_PER_SEC);
  if(bestPieces>=0){ FILE*f=fopen("/work/c/packsol.txt","w"); for(int i=0;i<nbestSol;i++){ for(int j=0;j<7;j++) fprintf(f,"%d %d ",bestSol[i][2*j],bestSol[i][2*j+1]); fprintf(f,"\n"); } fclose(f);}
  return 0;
}
