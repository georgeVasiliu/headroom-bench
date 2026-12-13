#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define NC (N*N)
#define MAXPL 18200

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

static int pl[MAXPL][7];
static int npl, nstd;
static int covStart[NC+1];
static int covList[130000];

static int board[NC];
static int npc;
static int bestBoard[NC]; static int bestScore=-1;
static int regc[NC]; static int rn;
static unsigned char inreg[NC];

static unsigned long long rng=88172645463325252ULL;
static unsigned long long xr(void){ rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; return rng;}
static int rnd(int n){ return (int)(xr()%(unsigned)n); }

static void build(void){
  npl=0;
  for(int si=0;si<8;si++){
    int mx=0,my=0;
    for(int k=0;k<7;k++){ if(SH[si][k][0]>mx)mx=SH[si][k][0]; if(SH[si][k][1]>my)my=SH[si][k][1]; }
    for(int oy=0;oy+my<N;oy++) for(int ox=0;ox+mx<N;ox++){
      for(int k=0;k<7;k++) pl[npl][k]=(oy+SH[si][k][1])*N+(ox+SH[si][k][0]);
      npl++;
    }
  }
  nstd=npl;
  for(int i=0;i<=NC;i++) covStart[i]=0;
  for(int p=0;p<nstd;p++) for(int k=0;k<7;k++) covStart[pl[p][k]+1]++;
  for(int i=0;i<NC;i++) covStart[i+1]+=covStart[i];
  int *fill=malloc(sizeof(int)*(NC+1));
  memcpy(fill,covStart,sizeof(int)*(NC+1));
  for(int p=0;p<nstd;p++) for(int k=0;k<7;k++) covList[fill[pl[p][k]]++]=p;
  free(fill);
}

static void placeP(int p){ for(int k=0;k<7;k++) board[pl[p][k]]=p+1; npc++; }
static void unplaceP(int p){ for(int k=0;k<7;k++) board[pl[p][k]]=0; npc--; }

static void saveSol(const char*path){
  FILE*f=fopen(path,"w"); if(!f) return;
  static char seen[MAXPL]; memset(seen,0,sizeof(seen));
  for(int i=0;i<NC;i++){ int v=board[i];
    if(v&&!seen[v]){ seen[v]=1; int p=v-1;
      for(int k=0;k<7;k++){int c=pl[p][k]; fprintf(f,"%d %d ",c%N,c/N);} fprintf(f,"\n"); } }
  fclose(f);
}

static void loadSol(const char*path){
  FILE*f=fopen(path,"r"); if(!f) return;
  int v[14];
  while(1){
    int r=fscanf(f,"%d %d %d %d %d %d %d %d %d %d %d %d %d %d",
      &v[0],&v[1],&v[2],&v[3],&v[4],&v[5],&v[6],&v[7],&v[8],&v[9],&v[10],&v[11],&v[12],&v[13]);
    if(r!=14) break;
    if(npl>=MAXPL) break;
    int ok=1; int cells[7];
    for(int k=0;k<7;k++){
      int x=v[2*k], y=v[2*k+1];
      if(x<0||x>=N||y<0||y>=N){ok=0;break;}
      cells[k]=y*N+x;
      if(board[cells[k]]){ok=0;break;}
    }
    if(!ok) continue;
    for(int k=0;k<7;k++){ pl[npl][k]=cells[k]; board[cells[k]]=npl+1; }
    npl++; npc++;
  }
  fclose(f);
}

/* randomized greedy fill restricted to free cells that are in region (or all if reg==0) */
static int greedyRegion(int useReg){
  int added=0, changed=1;
  int order[NC]; int no=0;
  while(changed){
    changed=0;
    no=0;
    if(useReg){ for(int k=0;k<rn;k++){ int c=regc[k]; if(!board[c]) order[no++]=c; } }
    else { for(int c=0;c<NC;c++) if(!board[c]) order[no++]=c; }
    if(no==0) break;
    for(int i=no-1;i>0;i--){ int j=rnd(i+1); int t=order[i]; order[i]=order[j]; order[j]=t; }
    for(int i=0;i<no;i++){
      int c=order[i];
      if(board[c]) continue;
      int s=covStart[c], e=covStart[c+1], n=e-s;
      int off=rnd(n);
      for(int t=0;t<n;t++){
        int p=covList[s+(t+off)%n]; int ok=1;
        for(int k=0;k<7;k++) if(board[pl[p][k]]||(useReg&&!inreg[pl[p][k]])){ok=0;break;}
        if(ok){ placeP(p); added++; changed=1; break; }
      }
    }
  }
  return added;
}

int main(int argc,char**argv){
  double TL=(argc>1)?atof(argv[1]):5.0;
  if(argc>2) rng=0x9E3779B97F4A7C15ULL*(unsigned long long)atoi(argv[2])+999;
  build();
  memset(board,0,sizeof(board)); npc=0;
  loadSol("/work/solution.txt");
  greedyRegion(0);
  bestScore=npc; memcpy(bestBoard,board,sizeof(board));
  printf("start %d\n",npc); fflush(stdout);
  saveSol("/work/solution.txt");

  int remlist[200];
  double t0=(double)clock()/CLOCKS_PER_SEC;
  long long iters=0,accepted=0,improved=0;
  while(1){
    double el=(double)clock()/CLOCKS_PER_SEC-t0;
    if(el>TL) break;
    iters++;
    int w=6+rnd(10), h=6+rnd(10), x0,y0;
    int r=rnd(100);
    if(r<85){
      int holes[128]; int nh=0;
      for(int i=0;i<NC;i++) if(!board[i]){ if(nh<128) holes[nh++]=i; }
      if(nh>0){ int c=holes[rnd(nh)]; x0=c%N-rnd(w); y0=c/N-rnd(h); }
      else { x0=rnd(N); y0=rnd(N); }
    } else { x0=rnd(N); y0=rnd(N); }
    int x1=x0+w, y1=y0+h;
    if(x0<0)x0=0; if(y0<0)y0=0; if(x1>N)x1=N; if(y1>N)y1=N;
    if(x1<=x0||y1<=y0) continue;
    int nrem=0;
    for(int y=y0;y<y1;y++) for(int x=x0;x<x1;x++){
      int v=board[y*N+x];
      if(v){ int p=v-1,dup=0;
        for(int k=0;k<nrem;k++) if(remlist[k]==p){dup=1;break;}
        if(!dup&&nrem<200) remlist[nrem++]=p; }
    }
    if(nrem==0) continue;
    memset(inreg,0,sizeof(inreg));
    for(int k=0;k<nrem;k++){ int p=remlist[k]; for(int j2=0;j2<7;j2++) inreg[pl[p][j2]]=1; }
    for(int y=y0;y<y1;y++) for(int x=x0;x<x1;x++) if(!board[y*N+x]) inreg[y*N+x]=1;
    for(int k=0;k<nrem;k++) unplaceP(remlist[k]);
    rn=0; for(int i=0;i<NC;i++) if(inreg[i]) regc[rn++]=i;
    int before=npc;
    greedyRegion(1);
    int got=npc-before;
    if(got>=nrem || (got==nrem-1 && rnd(4)==0)){
      accepted++;
      if(rnd(50)==0) greedyRegion(0);
    } else {
      /* revert: remove newly placed pieces in region, restore old */
      for(int k=0;k<rn;k++){ int v=board[regc[k]]; if(v) unplaceP(v-1); }
      for(int k=0;k<nrem;k++) placeP(remlist[k]);
    }
    if(npc>bestScore){
      bestScore=npc; memcpy(bestBoard,board,sizeof(board)); improved++;
      saveSol("/work/solution.txt");
      printf("t=%.2f it=%lld score=%d\n",el,iters,npc); fflush(stdout);
    }
  }
  memcpy(board,bestBoard,sizeof(board));
  saveSol("/work/solution.txt");
  printf("FINAL %d iters=%lld acc=%lld imp=%lld\n",bestScore,iters,accepted,improved);
  return 0;
}
