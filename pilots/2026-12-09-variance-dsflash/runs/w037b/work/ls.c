#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 47
#define CELLS (N*N)
#define MAXP 400
typedef struct { uint64_t rowmask[7]; int row[7]; int x[7],y[7]; int minx,maxx,miny,maxy; } Pl;
static Pl *pl; static int npl=0; static int *listhead,*listnext;
static int ori[8][7][2]; static int nori;
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static uint64_t occ[N];
static int grid[N][N];      /* -1 empty, else piece id */
static int px[MAXP][7], py[MAXP][7]; static int npieces=0;
static int bestgrid[MAXP][7][2]; static int bestn=0;
static int rndstate;
static inline int rnd(){ rndstate = rndstate*1103515245+12345; return (rndstate>>8)&0x7fffffff; }
static long long nodes, nodelimit;
/* recreate state */
static int wx0,wy0,wx1,wy1;
static int rcur[MAXP][7][2]; static int rn=0; static int rbest=0; static int rbestp[MAXP][7][2];
static void genori(){
 int seen[8][7][2]; int ns=0;
 for(int r=0;r<4;r++)for(int f=0;f<2;f++){
  int t[7][2];
  for(int i=0;i<7;i++){int x=base[i][0],y=base[i][1];
   for(int k=0;k<r;k++){int nx=y,ny=-x;x=nx;y=ny;}
   if(f)x=-x; t[i][0]=x;t[i][1]=y;}
  int mx=100,my=100;for(int i=0;i<7;i++){if(t[i][0]<mx)mx=t[i][0];if(t[i][1]<my)my=t[i][1];}
  for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}}
  int dup=0;for(int s=0;s<ns;s++){int eq=1;for(int i=0;i<7;i++)if(seen[s][i][0]!=t[i][0]||seen[s][i][1]!=t[i][1])eq=0;if(eq)dup=1;}
  if(!dup){for(int i=0;i<7;i++){seen[ns][i][0]=t[i][0];seen[ns][i][1]=t[i][1];}ns++;}
 }
 nori=ns; for(int s=0;s<ns;s++)for(int i=0;i<7;i++){ori[s][i][0]=seen[s][i][0];ori[s][i][1]=seen[s][i][1];}
}
static void genpl(){
 int cap = nori*N*N+16;
 pl=malloc(sizeof(Pl)*cap); listhead=malloc(sizeof(int)*CELLS); listnext=malloc(sizeof(int)*cap);
 for(int i=0;i<CELLS;i++)listhead[i]=-1;
 for(int s=0;s<nori;s++){
  int mx=0,my=0; for(int i=0;i<7;i++){if(ori[s][i][0]>mx)mx=ori[s][i][0];if(ori[s][i][1]>my)my=ori[s][i][1];}
  for(int dy=0;dy+my<N;dy++)for(int dx=0;dx+mx<N;dx++){
   Pl*p=&pl[npl]; p->minx=100;p->maxx=-1;p->miny=100;p->maxy=-1;
   for(int i=0;i<7;i++){int x=ori[s][i][0]+dx,y=ori[s][i][1]+dy;p->x[i]=x;p->y[i]=y;p->row[i]=y;p->rowmask[i]=1ULL<<x;
     if(x<p->minx)p->minx=x; if(x>p->maxx)p->maxx=x; if(y<p->miny)p->miny=y; if(y>p->maxy)p->maxy=y;}
   for(int i=0;i<7;i++){int cc=p->y[i]*N+p->x[i];listnext[npl]=listhead[cc];listhead[cc]=npl;}
   npl++;
  }
 }
}
static inline int fits(Pl*p){ for(int i=0;i<7;i++) if(occ[p->row[i]]&p->rowmask[i]) return 0; return 1;}
static inline void setocc(Pl*p,int v){ for(int i=0;i<7;i++){ if(v) occ[p->row[i]]|=p->rowmask[i]; else occ[p->row[i]]&=~p->rowmask[i]; } }
/* ---------- greedy fill ---------- */
static void greedy(){
 memset(occ,0,sizeof(occ));
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)grid[i][j]=-1;
 npieces=0;
 for(int y=0;y<N;y++)for(int x=0;x<N;x++){
  if((occ[y]>>x)&1ULL) continue;
  int c=y*N+x; int buf[64]; int cnt=0;
  for(int p=listhead[c];p>=0;p=listnext[p]) if(fits(&pl[p])) { if(cnt<64) buf[cnt++]=p; }
  if(cnt==0) continue;
  int pick=buf[rnd()%cnt];
  Pl*q=&pl[pick]; setocc(q,1);
  for(int j=0;j<7;j++){px[npieces][j]=q->x[j];py[npieces][j]=q->y[j];grid[q->y[j]][q->x[j]]=npieces;}
  npieces++;
 }
}
/* ---------- recreate dfs ---------- */
static void rdfs(int pos){
 nodes++; if(nodes>nodelimit) return;
 /* advance to first free cell inside window */
 while(pos<CELLS){
   int x=pos%N,y=pos/N;
   if(y>wy1) return;
   if(y>=wy0&&x>=wx0&&x<=wx1&&!((occ[y]>>x)&1ULL)) break;
   pos++;
 }
 if(pos>=CELLS){ if(rn>rbest){ rbest=rn; memcpy(rbestp,rcur,sizeof(int)*7*2*rn);} return; }
 int buf[64]; int cnt=0;
 for(int p=listhead[pos];p>=0;p=listnext[p]){
   Pl*q=&pl[p];
   if(q->minx<wx0||q->maxx>wx1||q->miny<wy0||q->maxy>wy1) continue;
   if(fits(q)){ if(cnt<64) buf[cnt++]=p; }
 }
 for(int i=cnt-1;i>0;i--){int j=rnd()%(i+1);int t=buf[i];buf[i]=buf[j];buf[j]=t;}
 for(int i=0;i<cnt;i++){
   Pl*q=&pl[buf[i]]; setocc(q,1);
   for(int j=0;j<7;j++){rcur[rn][j][0]=q->x[j];rcur[rn][j][1]=q->y[j];}
   rn++;
   if(rn + (npieces) > bestn && 0) {}
   rdfs(pos+1);
   rn--; setocc(q,0);
   if(nodes>nodelimit) return;
 }
}
static void savefile(const char*path,int n,int arr[][7][2]){
 FILE*f=fopen(path,"w");
 for(int i=0;i<n;i++){for(int j=0;j<7;j++)fprintf(f,"%d %d%s",arr[i][j][0],arr[i][j][1],j==6?"\n":" ");}
 fclose(f);
}
static void savegrid(const char*path){
 FILE*f=fopen(path,"w");
 for(int i=0;i<npieces;i++){for(int j=0;j<7;j++)fprintf(f,"%d %d%s",px[i][j],py[i][j],j==6?"\n":" ");}
 fclose(f);
}
int main(int argc,char**argv){
 int seed=argc>1?atoi(argv[1]):1;
 double tlimit=argc>2?atof(argv[2]):30.0;
 int wsize=argc>3?atoi(argv[3]):12;
 long long nodlim=argc>4?atoll(argv[4]):20000;
 rndstate=seed*12345+7;
 genori(); genpl();
 clock_t t0=clock();
 greedy();
 if(npieces>bestn){bestn=npieces;}
 printf("initial greedy: %d\n",npieces);
 savegrid("current.txt");
 int iters=0,accepts=0;
 int W=wsize;
 while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
  iters++;
  /* pick window: around a random empty cell (bias) or random */
  int ex=-1,ey=-1;
  /* find random empty cell */
  int tries=0;
  while(tries<200){int rx=rnd()%N,ry=rnd()%N; if(!((occ[ry]>>rx)&1ULL)){ex=rx;ey=ry;break;} tries++;}
  if(ex<0){ex=rnd()%N;ey=rnd()%N;}
  wx0=ex-rnd()%(W+1); wy0=ey-rnd()%(W+1);
  wx1=wx0+W-1; wy1=wy0+W-1;
  if(wx0<0){wx1-=wx0;wx0=0;} if(wy0<0){wy1-=wy0;wy0=0;}
  if(wx1>N-1){wx0-=wx1-(N-1);wx1=N-1;} if(wy1>N-1){wy0-=wy1-(N-1);wy1=N-1;}
  if(wx0<0)wx0=0; if(wy0<0)wy0=0;
  /* remove pieces intersecting window */
  int removed=0;
  for(int i=0;i<npieces;i++){
    int hit=0;
    for(int j=0;j<7;j++){int x=px[i][j],y=py[i][j]; if(x>=wx0&&x<=wx1&&y>=wy0&&y<=wy1){hit=1;break;}}
    if(hit){
      for(int j=0;j<7;j++){occ[py[i][j]]&=~(1ULL<<px[i][j]); grid[py[i][j]][px[i][j]]=-1;}
      /* swap with last */
      npieces--;
      for(int j=0;j<7;j++){px[i][j]=px[npieces][j];py[i][j]=py[npieces][j];}
      i--;
      removed++;
    }
  }
  nodes=0; nodelimit=nodlim; rn=0; rbest=0;
  rdfs(wy0*N+wx0);
  if(rbest>=removed){
    accepts++;
    for(int i=0;i<rbest;i++){
      for(int j=0;j<7;j++){px[npieces][j]=rbestp[i][j][0];py[npieces][j]=rbestp[i][j][1];}
      Pl*q=NULL; (void)q;
      for(int j=0;j<7;j++){occ[py[npieces][j]]|=1ULL<<px[npieces][j];grid[py[npieces][j]][px[npieces][j]]=npieces;}
      npieces++;
    }
    if(npieces>bestn){bestn=npieces; savegrid("current.txt"); printf("iter %d: best=%d (accepts %d)\n",iters,bestn,accepts); fflush(stdout);}
  } else {
    /* restore removed pieces: they are lost! need to keep them */
    fprintf(stderr,"BUG: lost pieces\n"); exit(1);
  }
 }
 printf("final best=%d iters=%d accepts=%d\n",bestn,iters,accepts);
 savegrid("current.txt");
 return 0;
}
