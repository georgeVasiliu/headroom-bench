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
static int plIdx[8][N][N];

static int board[NC];
static int npc;

static int regc[NC]; static int rn;
static unsigned char freec[NC];
static int stk[128], beststk[128], sp, bestn;
static long long nodes, nodelimit;
static int pruned;
static int bestBoard[NC]; static int bestScore=-1;

static unsigned long long rng=88172645463325252ULL;
static unsigned long long xr(void){ rng^=rng<<13; rng^=rng>>7; rng^=rng<<17; return rng;}
static int rnd(int n){ return (int)(xr()%(unsigned)n); }

static void build(void){
  npl=0;
  for(int si=0;si<8;si++) for(int oy=0;oy<N;oy++) for(int ox=0;ox<N;ox++) plIdx[si][oy][ox]=-1;
  for(int si=0;si<8;si++){
    int mx=0,my=0;
    for(int k=0;k<7;k++){ if(SH[si][k][0]>mx)mx=SH[si][k][0]; if(SH[si][k][1]>my)my=SH[si][k][1]; }
    for(int oy=0;oy+my<N;oy++) for(int ox=0;ox+mx<N;ox++){
      int cells[7];
      for(int k=0;k<7;k++) cells[k]=(oy+SH[si][k][1])*N+(ox+SH[si][k][0]);
      for(int k=0;k<7;k++) pl[npl][k]=cells[k];
      plIdx[si][oy][ox]=npl; npl++;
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

static void placeP(int p){ for(int k=0;k<7;k++) board[pl[p][k]]=p+1; npc++; }
static void unplaceP(int p){ for(int k=0;k<7;k++) board[pl[p][k]]=0; npc--; }

/* count available placements for free cell c, early exit at cap */
static int avail(int c,int cap){
  int s=covStart[c],e=covStart[c+1],cnt=0;
  for(int i=s;i<e;i++){
    int p=covList[i]; int ok=1;
    for(int k=0;k<7;k++) if(!freec[pl[p][k]]){ok=0;break;}
    if(ok){ if(++cnt>=cap) return cnt; }
  }
  return cnt;
}

static void dfs(void){
  if(nodes>nodelimit){pruned=1;return;}
  nodes++;
  /* sampled MRV over first SAMPLE free region cells */
  int bestc=-1, bestcnt=99;
  int seen=0;
  for(int i=0;i<rn && seen<14;i++){
    int c=regc[i];
    if(!freec[c]) continue;
    seen++;
    int a=avail(c,2);
    if(a==0){ bestc=c; bestcnt=0; break; }
    if(a<bestcnt){ bestcnt=a; bestc=c; if(a==1) break; }
  }
  if(bestc<0){ if(sp>bestn){bestn=sp;memcpy(beststk,stk,sp*sizeof(int));} return; }
  int c=bestc;
  int s=covStart[c], e=covStart[c+1], n=e-s;
  int off=(n>1)?rnd(n):0;
  for(int t=0;t<n;t++){
    int p=covList[s+(t+off)%n];
    int ok=1;
    for(int k=0;k<7;k++) if(!freec[pl[p][k]]){ok=0;break;}
    if(ok){
      for(int k=0;k<7;k++) freec[pl[p][k]]=0;
      stk[sp++]=p;
      dfs();
      sp--;
      for(int k=0;k<7;k++) freec[pl[p][k]]=1;
      if(pruned) return;
    }
  }
  if(sp>bestn){bestn=sp;memcpy(beststk,stk,sp*sizeof(int));}
}

static void saveSol(const char*path){
  FILE*f=fopen(path,"w");
  if(!f) return;
  static char seen[17000];
  memset(seen,0,sizeof(seen));
  for(int i=0;i<NC;i++){
    int v=board[i];
    if(v && !seen[v]){ seen[v]=1; int p=v-1;
      for(int k=0;k<7;k++){ int c=pl[p][k]; fprintf(f,"%d %d ",c%N,c/N);} fprintf(f,"\n"); }
  }
  fclose(f);
}

/* greedy fill: place any piece covering a hole, repeat */
static int greedyFill(void){
  int added=0, changed=1;
  while(changed){
    changed=0;
    for(int c=0;c<NC;c++){
      if(board[c]) continue;
      int s=covStart[c], e=covStart[c+1];
      for(int i=s;i<e;i++){
        int p=covList[i]; int ok=1;
        for(int k=0;k<7;k++) if(board[pl[p][k]]){ok=0;break;}
        if(ok){ placeP(p); added++; changed=1; break; }
      }
    }
  }
  return added;
}

int main(int argc,char**argv){
  double TL=(argc>1)?atof(argv[1]):10.0;
  if(argc>2) rng=0x9E3779B97F4A7C15ULL*(unsigned long long)atoi(argv[2])+12345;
  build();
  memset(board,0,sizeof(board)); npc=0;
  static const int TOR[14][3]={{3,0,0},{3,4,12},{7,4,13},{7,0,1},{3,3,2},{7,3,3},{3,6,4},{7,6,5},{3,2,6},{7,2,7},{3,5,8},{7,5,9},{3,1,10},{7,1,11}};
  for(int i=-2;i<=8;i++) for(int j=-1;j<=4;j++) for(int t=0;t<14;t++){
    int si=TOR[t][0], ox=TOR[t][1]+7*i, oy=TOR[t][2]+14*j;
    if(ox<0||ox>=N||oy<0||oy>=N) continue;
    int p=plIdx[si][oy][ox];
    if(p<0) continue;
    int ok=1; for(int k=0;k<7;k++) if(board[pl[p][k]]){ok=0;break;}
    if(ok) placeP(p);
  }
  greedyFill();
  bestScore=npc; memcpy(bestBoard,board,sizeof(board));
  printf("init %d\n",npc); fflush(stdout);
  saveSol("/work/solution.txt");

  int remlist[160];
  double t0=(double)clock()/CLOCKS_PER_SEC;
  long long iters=0,accepted=0,improved=0;
  while(1){
    double el=(double)clock()/CLOCKS_PER_SEC-t0;
    if(el>TL) break;
    iters++;
    int w,h,x0,y0;
    int r=rnd(100);
    if(r<80){
      int holes[96]; int nh=0;
      for(int i=0;i<NC;i++) if(!board[i]){ if(nh<96) holes[nh++]=i; }
      if(nh>0){ int c=holes[rnd(nh)]; w=9+rnd(7); h=9+rnd(7); x0=c%N-rnd(w); y0=c/N-rnd(h); }
      else { w=10+rnd(7); h=10+rnd(7); x0=rnd(N); y0=rnd(N); }
    } else { w=9+rnd(9); h=9+rnd(9); x0=rnd(N); y0=rnd(N); }
    int x1=x0+w, y1=y0+h;
    if(x0<0)x0=0; if(y0<0)y0=0; if(x1>N)x1=N; if(y1>N)y1=N;
    if(x1<=x0||y1<=y0) continue;
    int nrem=0;
    for(int y=y0;y<y1;y++) for(int x=x0;x<x1;x++){
      int v=board[y*N+x];
      if(v){ int p=v-1,dup=0;
        for(int k=0;k<nrem;k++) if(remlist[k]==p){dup=1;break;}
        if(!dup && nrem<160) remlist[nrem++]=p; }
    }
    if(nrem==0) continue;
    static unsigned char inReg[NC];
    memset(inReg,0,sizeof(inReg));
    for(int k=0;k<nrem;k++){ int p=remlist[k]; for(int j2=0;j2<7;j2++) inReg[pl[p][j2]]=1; }
    for(int y=y0;y<y1;y++) for(int x=x0;x<x1;x++) if(!board[y*N+x]) inReg[y*N+x]=1;
    for(int k=0;k<nrem;k++) unplaceP(remlist[k]);
    rn=0; for(int i=0;i<NC;i++) if(inReg[i]) regc[rn++]=i;
    memset(freec,0,sizeof(freec));
    for(int k=0;k<rn;k++) freec[regc[k]]=1;
    nodes=0; pruned=0; sp=0; bestn=0;
    nodelimit=8000+200*rnd(160);
    dfs();
    int acc = (bestn>=nrem) || (bestn==nrem-1 && rnd(8)==0);
    if(acc){
      accepted++;
      for(int k=0;k<bestn;k++) placeP(beststk[k]);
      greedyFill();
    } else {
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
