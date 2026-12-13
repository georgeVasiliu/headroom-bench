#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 47
#define CELLS (N*N)
#define MAXP 340
typedef struct { uint64_t rowmask[7]; int row[7]; int x[7],y[7]; int minx,maxx,miny,maxy; } Pl;
static Pl *pl; static int npl=0; static int *listhead,*listnext;
static int ori[8][7][2]; static int nori;
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static uint64_t occ[N];
static int px[MAXP][7], py[MAXP][7]; static int npieces=0;
static int rndstate;
static inline int rnd(){ rndstate=rndstate*1103515245+12345; return (rndstate>>8)&0x7fffffff; }
static long long nodes,nodelimit;
static double tlimit; static clock_t t0;
static int bestn=0;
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
 int cap=nori*N*N+16;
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
static inline int fits(Pl*p){for(int i=0;i<7;i++)if(occ[p->row[i]]&p->rowmask[i])return 0;return 1;}
static inline void setocc(Pl*p,int v){for(int i=0;i<7;i++){if(v)occ[p->row[i]]|=p->rowmask[i];else occ[p->row[i]]&=~p->rowmask[i];}}
static void savegrid(const char*path,int n,int arr[][7],int arr2[][7]){
 FILE*f=fopen(path,"w");
 for(int i=0;i<n;i++){for(int j=0;j<7;j++)fprintf(f,"%d %d%s",arr[i][j],arr2[i][j],j==6?"\n":" ");}
 fclose(f);
}
/* window recreate */
static int wx0,wy0,wx1,wy1;
static int rcur[MAXP][7][2]; static int rn=0; static int rbest=0; static int rbestp[MAXP][7][2];
static void rdfs(int pos){
 if(nodes>nodelimit) return;
 nodes++;
 while(pos<CELLS){
   int x=pos%N,y=pos/N;
   if(y>wy1) { pos=CELLS; break; }
   if(y>=wy0&&x>=wx0&&x<=wx1&&!((occ[y]>>x)&1ULL)) break;
   pos++;
 }
 if(pos>=CELLS){ if(rn>rbest){ rbest=rn; memcpy(rbestp,rcur,sizeof(int)*14*rn);} return; }
 int buf[64]; int sc[64]; int cnt=0;
 for(int p=listhead[pos];p>=0;p=listnext[p]){
   Pl*q=&pl[p];
   if(q->minx<wx0||q->maxx>wx1||q->miny<wy0||q->maxy>wy1) continue;
   if(!fits(q)) continue;
   int s=0;
   for(int i=0;i<7;i++){int x=q->x[i],y=q->y[i];
     if(y==0||((occ[y-1]>>x)&1ULL))s++; if(y==N-1||((occ[y+1]>>x)&1ULL))s++;
     if(x==0||((occ[y]>>(x-1))&1ULL))s++; if(x==N-1||((occ[y]>>(x+1))&1ULL))s++; }
   s += rnd()%3;
   if(cnt<64){buf[cnt]=p;sc[cnt]=s;cnt++;}
 }
 for(int i=1;i<cnt;i++){int k=buf[i],v=sc[i],j=i-1;while(j>=0&&sc[j]<v){buf[j+1]=buf[j];sc[j+1]=sc[j];j--;}buf[j+1]=k;sc[j+1]=v;}
 for(int i=0;i<cnt;i++){
   Pl*q=&pl[buf[i]]; setocc(q,1);
   for(int j=0;j<7;j++){rcur[rn][j][0]=q->x[j];rcur[rn][j][1]=q->y[j];}
   rn++;
   if(rn>rbest){ rbest=rn; memcpy(rbestp,rcur,sizeof(int)*14*rn);} 
   rdfs(pos+1);
   rn--; setocc(q,0);
   if(nodes>nodelimit) return;
 }
 occ[pos/N] |= 1ULL<<(pos%N);
 rdfs(pos+1);
 occ[pos/N] &= ~(1ULL<<(pos%N));
}
int main(int argc,char**argv){
 int seed=argc>1?atoi(argv[1]):1;
 tlimit=argc>2?atof(argv[2]):30.0;
 int W=argc>3?atoi(argv[3]):12;
 nodelimit=argc>4?atoll(argv[4]):200000LL;
 genori(); genpl(); rndstate=seed*1234+99; t0=clock();
 /* initial greedy via full-board descent */
 memset(occ,0,sizeof(occ)); npieces=0; nodes=0;
 { int pos=0;
   /* simple iterative descent with scoring */
   while(1){
     while(pos<CELLS && ((occ[pos/N]>>(pos%N))&1ULL)) pos++;
     if(pos>=CELLS) break;
     int buf[64],sc[64],cnt=0;
     for(int p=listhead[pos];p>=0;p=listnext[p]){
       Pl*q=&pl[p]; if(!fits(q))continue;
       int s=0;
       for(int i=0;i<7;i++){int x=q->x[i],y=q->y[i];
         if(y==0||((occ[y-1]>>x)&1ULL))s++; if(y==N-1||((occ[y+1]>>x)&1ULL))s++;
         if(x==0||((occ[y]>>(x-1))&1ULL))s++; if(x==N-1||((occ[y]>>(x+1))&1ULL))s++;}
       s+=rnd()%4;
       if(cnt<64){buf[cnt]=p;sc[cnt]=s;cnt++;}
     }
     if(cnt==0){ occ[pos/N]|=1ULL<<(pos%N); pos++; continue; }
     for(int i=1;i<cnt;i++){int k=buf[i],v=sc[i],j=i-1;while(j>=0&&sc[j]<v){buf[j+1]=buf[j];sc[j+1]=sc[j];j--;}buf[j+1]=k;sc[j+1]=v;}
     Pl*q=&pl[buf[0]]; setocc(q,1);
     for(int j=0;j<7;j++){px[npieces][j]=q->x[j];py[npieces][j]=q->y[j];}
     npieces++; pos++;
   }
 }
 printf("initial=%d\n",npieces); fflush(stdout);
 bestn=npieces; savegrid("solution.txt",npieces,px,py);
 int iters=0;
 while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
  iters++;
  /* pick window around random empty cell */
  int ex=-1,ey=-1;
  for(int t=0;t<300;t++){int rx=rnd()%N,ry=rnd()%N; if(!((occ[ry]>>rx)&1ULL)){ex=rx;ey=ry;break;}}
  if(ex<0){ex=rnd()%N;ey=rnd()%N;}
  wx0=ex-rnd()%(W+1); wy0=ey-rnd()%(W+1);
  wx1=wx0+W-1; wy1=wy0+W-1;
  if(wx0<0){wx1-=wx0;wx0=0;} if(wy0<0){wy1-=wy0;wy0=0;}
  if(wx1>N-1){wx0-=wx1-(N-1);wx1=N-1;} if(wy1>N-1){wy0-=wy1-(N-1);wy1=N-1;}
  if(wx0<0)wx0=0; if(wy0<0)wy0=0;
  int remp[MAXP][7][2]; int nrem=0;
  for(int i=0;i<npieces;i++){
    int hit=0;
    for(int j=0;j<7;j++){int x=px[i][j],y=py[i][j]; if(x>=wx0&&x<=wx1&&y>=wy0&&y<=wy1){hit=1;break;}}
    if(hit){
      for(int j=0;j<7;j++){remp[nrem][j][0]=px[i][j];remp[nrem][j][1]=py[i][j]; occ[py[i][j]]&=~(1ULL<<px[i][j]);}
      nrem++;
      npieces--;
      for(int j=0;j<7;j++){px[i][j]=px[npieces][j];py[i][j]=py[npieces][j];}
      i--;
    }
  }
  nodes=0; rn=0; rbest=0;
  rdfs(wy0*N+wx0);
  if(rbest>=nrem){
    for(int i=0;i<rbest;i++){for(int j=0;j<7;j++){px[npieces][j]=rbestp[i][j][0];py[npieces][j]=rbestp[i][j][1];occ[rbestp[i][j][1]]|=1ULL<<rbestp[i][j][0];} npieces++;}
    if(npieces>bestn){bestn=npieces; savegrid("solution.txt",npieces,px,py); printf("iter %d best=%d\n",iters,bestn); fflush(stdout);}
  } else {
    for(int i=0;i<nrem;i++){for(int j=0;j<7;j++){px[npieces][j]=remp[i][j][0];py[npieces][j]=remp[i][j][1];occ[remp[i][j][1]]|=1ULL<<remp[i][j][0];} npieces++;}
  }
 }
 printf("final best=%d iters=%d\n",bestn,iters);
 savegrid("solution.txt",bestn,px,py);
 return 0;
}
