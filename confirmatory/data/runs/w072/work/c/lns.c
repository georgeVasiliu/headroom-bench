#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define N 47
#define MAXP 340
typedef unsigned long long u64;

typedef struct { int dx[7], dy[7]; } Pat;
static Pat pat[64]; static int npat;
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int cmp2(const void*a,const void*b){const int*p=a,*q=b; if(p[0]!=q[0])return p[0]-q[0]; return p[1]-q[1];}

static u64 occ[N];           // bitmask per row
static int cur[MAXP][14];  // current solution pieces
static int ncur;
static int best[MAXP][14]; static int nbest;
static int addp[80][14]; static int nadd;
static int bestAdd[80][14]; static int nbestAdd;

static unsigned long long rs=88172645463325252ULL;
static inline unsigned long long rnd(){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline int rndi(int n){ return (int)(rnd()%n); }

void genPat(){
  int cur2[7][2], tmp[7][2];
  int seen[8][7][2]; int nseen=0;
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
      int ax=seen[s][k][0], ay=seen[s][k][1];
      Pat p; int ok=1;
      for(int i=0;i<7;i++){ p.dx[i]=seen[s][i][0]-ax; p.dy[i]=seen[s][i][1]-ay; }
      for(int q=0;q<npat;q++){ int eq=1; for(int i=0;i<7;i++) if(pat[q].dx[i]!=p.dx[i]||pat[q].dy[i]!=p.dy[i]){eq=0;break;} if(eq){ok=0;break;} }
      if(ok) pat[npat++]=p;
  }
}

static inline int fits(int x,int y,int p){
  for(int i=0;i<7;i++){
    int cx=x+pat[p].dx[i], cy=y+pat[p].dy[i];
    if((unsigned)cx>=N||(unsigned)cy>=N) return 0;
    if(occ[cy]>>cx & 1ULL) return 0;
  }
  return 1;
}
static inline void place(int *dst,int x,int y,int p){
  for(int i=0;i<7;i++){ int cx=x+pat[p].dx[i], cy=y+pat[p].dy[i]; occ[cy]|=1ULL<<cx; dst[2*i]=cx; dst[2*i+1]=cy; }
}
static inline void placeCells(int *c){ for(int i=0;i<7;i++) occ[c[2*i+1]]|=1ULL<<c[2*i]; }
static inline void unplace(int *src){
  for(int i=0;i<7;i++) occ[src[2*i+1]]&=~(1ULL<<src[2*i]);
}

// ---- window DFS ----
static int wx0,wy0,ww,wh;
static u64 winEmpty;
static long long nodes, nodeLimit;
static int target; // number of window cells
static int nEmpty;

static int dfsWin(int depth){
  if(++nodes>nodeLimit) return 0;
  if(winEmpty==0){ if(nadd>nbestAdd){ nbestAdd=nadd; memcpy(bestAdd,addp,sizeof(addp)); } return 0; }
  int b=__builtin_ctzll(winEmpty);
  int x=wx0+(b%ww), y=wy0+(b/ww);
  int any=0;
  int order[64]; int no=0;
  for(int p=0;p<npat;p++) if(fits(x,y,p)) order[no++]=p;
  // shuffle
  for(int i=no-1;i>0;i--){int j=rndi(i+1); int t=order[i];order[i]=order[j];order[j]=t;}
  for(int k=0;k<no;k++){
    int p=order[k];
    place(addp[nadd],x,y,p); nadd++;
    // update winEmpty: clear bits of cells inside window
    u64 saved=winEmpty;
    for(int i=0;i<7;i++){ int cx=x+pat[p].dx[i], cy=y+pat[p].dy[i];
      if(cx>=wx0&&cx<wx0+ww&&cy>=wy0&&cy<wy0+wh) winEmpty&=~(1ULL<<((cy-wy0)*ww+(cx-wx0)));
    }
    dfsWin(depth+1);
    winEmpty=saved;
    nadd--; unplace(addp[nadd]);
    if(nodes>nodeLimit) return 0;
  }
  // option: leave cell empty
  winEmpty&=~(1ULL<<b);
  dfsWin(depth);
  winEmpty|=1ULL<<b;
  return 0;
}

static void writeSol(const char*path,int sol[][14],int n){
  FILE*f=fopen(path,"w");
  for(int i=0;i<n;i++){ for(int j=0;j<7;j++) fprintf(f,"%d %d ",sol[i][j*2],sol[i][j*2+1]); fprintf(f,"\n"); }
  fclose(f);
}

int main(int argc,char**argv){
  genPat();
  double tlimit = argc>1? atof(argv[1]) : 30.0;
  nodeLimit = argc>2? atol(argv[2]) : 3000;
  int winSize = argc>3? atoi(argv[3]) : 8;
  rs ^= (unsigned long long)(argc>4?atol(argv[4]):time(NULL))*2654435761ULL;
  clock_t t0=clock();
  // initial greedy: scan cells in order, random piece choice
  memset(occ,0,sizeof(occ)); ncur=0;
  for(int y=0;y<N;y++)for(int x=0;x<N;x++){
    if(occ[y]>>x&1ULL) continue;
    int order[64],no=0;
    for(int p=0;p<npat;p++) if(fits(x,y,p)) order[no++]=p;
    if(no==0) continue;
    int p=order[rndi(no)];
    place(cur[ncur],x,y,p); ncur++;
  }
  memcpy(best,cur,sizeof(cur)); nbest=ncur;
  fprintf(stderr,"init greedy: %d pieces, holes=%d\n",ncur,N*N-7*ncur);
  long long iters=0, accepted=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC < tlimit){
    iters++;
    // choose window
    ww=winSize; wh=winSize;
    if(rnd()%2==0){
      // center on a random empty cell
      // find holes
      int hx[256],hy[256],nh=0;
      for(int y=0;y<N&&nh<256;y++)for(int x=0;x<N&&nh<256;x++) if(!(occ[y]>>x&1ULL)){hx[nh]=x;hy[nh]=y;nh++;}
      if(nh==0){ fprintf(stderr,"perfect!\n"); break; }
      int k=rndi(nh); wx0=hx[k]-ww/2; wy0=hy[k]-wh/2;
    } else { wx0=rndi(N-ww+1); wy0=rndi(N-wh+1); }
    if(wx0<0)wx0=0; if(wy0<0)wy0=0;
    if(wx0+ww>N)wx0=N-ww; if(wy0+wh>N)wy0=N-wh;
    // remove pieces intersecting window
    static int keep[MAXP][14]; int nkeep=0;
    for(int i=0;i<ncur;i++){
      int hit=0;
      for(int j=0;j<7;j++){ int cx=cur[i][j*2],cy=cur[i][j*2+1];
        if(cx>=wx0&&cx<wx0+ww&&cy>=wy0&&cy<wy0+wh){hit=1;break;} }
      if(hit){ for(int j=0;j<7;j++) occ[cur[i][j*2+1]]&=~(1ULL<<cur[i][j*2]); }
      else { memcpy(keep[nkeep],cur[i],sizeof(cur[i])); nkeep++; }
    }
    // set winEmpty
    winEmpty=0;
    for(int y=wy0;y<wy0+wh;y++)for(int x=wx0;x<wx0+ww;x++)
      if(!(occ[y]>>x&1ULL)) winEmpty|=1ULL<<((y-wy0)*ww+(x-wx0));
    nodes=0; nadd=0; nbestAdd=0;
    // heuristic: if winEmpty has k bits, bestAdd<=k/7
    if(winEmpty) dfsWin(0);
    int newN=nkeep+nbestAdd;
    if(iters<40) fprintf(stderr,"it %lld: ncur=%d removed=%d kept=%d bestAdd=%d nodes=%lld newN=%d\n",iters,ncur,ncur-nkeep,nkeep,nbestAdd,nodes,newN);
    if(newN>=ncur || (rnd()%100)<2){
      // accept: rebuild
      for(int i=0;i<nkeep;i++) memcpy(cur[i],keep[i],sizeof(keep[i]));
      ncur=nkeep;
      for(int i=0;i<nbestAdd;i++){ memcpy(cur[ncur],bestAdd[i],sizeof(cur[ncur])); placeCells(cur[ncur]); ncur++; }
      accepted++;
      if(ncur>nbest){ nbest=ncur; memcpy(best,cur,sizeof(cur)); 
        char buf[64]; sprintf(buf,"/work/sol_%d.txt",nbest); writeSol(buf,best,nbest);
        fprintf(stderr,"[%.1fs] new best %d (holes %d) iters=%lld\n",(double)(clock()-t0)/CLOCKS_PER_SEC,nbest,N*N-7*nbest,iters);
      }
    } else {
      // revert: restore removed pieces
      for(int i=0;i<ncur;i++){
        int hit=0;
        for(int j=0;j<7;j++){ int cx=cur[i][j*2],cy=cur[i][j*2+1];
          if(cx>=wx0&&cx<wx0+ww&&cy>=wy0&&cy<wy0+wh){hit=1;break;} }
        if(hit) for(int j=0;j<7;j++) occ[cur[i][j*2+1]]|=1ULL<<cur[i][j*2];
      }
    }
  }
  if(nbest<ncur){ nbest=ncur; memcpy(best,cur,sizeof(cur)); }
  writeSol("/work/best.txt",best,nbest);
  fprintf(stderr,"final best %d holes %d iters=%lld accepted=%lld time=%.2f\n",nbest,N*N-7*nbest,iters,accepted,(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
