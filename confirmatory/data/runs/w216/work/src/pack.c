#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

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
#define N 47
typedef unsigned long long u64;
static u64 board[N];
#define MAXP 40000
static int nplace;
static int pc[MAXP][7]; // cell ids y*N+x
static int pbycell[N*N][64];
static int npbycell[N*N];
static int best=0;
static int bestsol[MAXP];
static int nbestsol;

static unsigned long long rs;
static inline unsigned rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return (unsigned)(rs>>32);}

static int solbuf[400];

static void greedy(){
  memset(board,0,sizeof(board));
  int cnt=0;
  // blocked cells
  static unsigned char blocked[N*N];
  memset(blocked,0,sizeof(blocked));
  for(;;){
    // find first empty unblocked cell
    int c=-1;
    for(int i=0;i<N*N;i++){
      int y=i/N,x=i%N;
      if(blocked[i]) continue;
      if(board[y]>>x&1) continue;
      c=i;break;
    }
    if(c<0) break;
    int y=c/N,x=c%N;
    // collect feasible placements
    int cand[64]; int nc=0;
    for(int k=0;k<npbycell[c];k++){
      int p=pbycell[c][k];
      int ok=1;
      for(int t=0;t<7;t++){int q=pc[p][t];int yy=q/N,xx=q%N; if(blocked[q]||(board[yy]>>xx&1)){ok=0;break;}}
      if(ok) cand[nc++]=p;
    }
    if(nc==0){ blocked[c]=1; continue;}
    int p=cand[rnd()%nc];
    for(int t=0;t<7;t++){int q=pc[p][t];board[q/N]|=1ULL<<(q%N);}
    solbuf[cnt++]=p;
  }
  if(cnt>best){
    best=cnt; nbestsol=cnt; memcpy(bestsol,solbuf,sizeof(int)*cnt);
    printf("best %d\n",best); fflush(stdout);
  }
}

int main(int argc,char**argv){
  rs=argc>1?strtoull(argv[1],0,10):12345;
  long iters=argc>2?atol(argv[2]):100000;
  memset(npbycell,0,sizeof(npbycell));
  nplace=0;
  for(int s=0;s<8;s++) for(int y=0;y<N;y++) for(int x=0;x<N;x++){
    int ok=1; int cells[7];
    for(int t=0;t<7;t++){
      int px=x+SH[s][t][0],py=y+SH[s][t][1];
      if(px<0||px>=N||py<0||py>=N){ok=0;break;}
      cells[t]=py*N+px;
    }
    if(!ok) continue;
    // dedupe against existing? skip (dup fine but waste) - do dedupe cheap via sorted check
    int dup=0;
    for(int i=0;i<7&&!dup;i++)for(int j=i+1;j<7;j++) if(cells[i]==cells[j]) dup=1;
    if(dup) continue;
    // dedupe
    int sorted[7]; memcpy(sorted,cells,sizeof(sorted));
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(sorted[j]<sorted[i]){int tmp=sorted[i];sorted[i]=sorted[j];sorted[j]=tmp;}
    int ex=0;
    for(int k=0;k<nplace&&!ex;k++){
      int same=1;
      for(int t=0;t<7;t++) if(pc[k][t]!=sorted[t]){same=0;break;}
      if(same) ex=1;
    }
    if(ex) continue;
    for(int t=0;t<7;t++) pc[nplace][t]=sorted[t];
    for(int t=0;t<7;t++){int q=sorted[t]; if(npbycell[q]<64) pbycell[q][npbycell[q]++]=nplace;}
    nplace++;
  }
  fprintf(stderr,"nplace=%d\n",nplace);
  for(long it=0;it<iters;it++) greedy();
  FILE*f=fopen("/work/best.txt","w");
  for(int i=0;i<nbestsol;i++){
    for(int t=0;t<7;t++){int q=bestsol[i]>-1?0:0;}
    // print cells sorted (pc order) as x y
    for(int t=0;t<7;t++){int q=pc[bestsol[i]][t]; fprintf(f,"%d %d ",q%N,q/N);}
    fprintf(f,"\n");
  }
  fclose(f);
  printf("FINAL best=%d\n",best);
  return 0;
}
