#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 47
#define CELLS (N*N)
static int ori[8][7][2]; static int nori;
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
/* placements */
typedef struct { uint64_t rowmask[7]; int row[7]; int x[7],y[7]; } Pl;
static Pl *pl; static int npl=0;
static int *listhead, *listnext;
static uint64_t occ[N];
static int chosen[400]; static int nhole; static int holepos[64];
static int bestn; static int bestchosen[400]; static int bestholepos[64]; static int bestnhole;
static long long nodes=0; static long long nodelimit;
static int rndstate;
static inline int rnd(){ rndstate = rndstate*1103515245+12345; return (rndstate>>8)&0x7fffffff; }
static int HOLEB=4;
static int curpieces=0;
static int solveto; /* stop when pieces >= solveto */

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
 int cap = nori*N*N*2+16;
 pl = malloc(sizeof(Pl)*cap);
 listhead = malloc(sizeof(int)*CELLS); listnext = malloc(sizeof(int)*cap);
 for(int i=0;i<CELLS;i++)listhead[i]=-1;
 for(int s=0;s<nori;s++){
   int mx=0,my=0; for(int i=0;i<7;i++){if(ori[s][i][0]>mx)mx=ori[s][i][0];if(ori[s][i][1]>my)my=ori[s][i][1];}
   for(int dy=0;dy+my<N;dy++)for(int dx=0;dx+mx<N;dx++){
     Pl *p=&pl[npl]; memset(p,0,sizeof(Pl));
     int ok=1;
     for(int i=0;i<7;i++){int x=ori[s][i][0]+dx,y=ori[s][i][1]+dy; p->x[i]=x;p->y[i]=y; p->row[i]=y; p->rowmask[i]=1ULL<<x;}
     for(int i=0;i<7;i++){ if(occ[p->row[i]] & p->rowmask[i]) {ok=0;break;} }
     if(!ok) continue;
     for(int i=0;i<7;i++){ int cc=p->y[i]*N+p->x[i]; listnext[npl]=listhead[cc]; listhead[cc]=npl; }
     npl++;
   }
 }
 fprintf(stderr,"nori=%d npl=%d\n",nori,npl);
}
static int plfit(Pl*p){
 for(int i=0;i<7;i++) if(occ[p->row[i]] & p->rowmask[i]) return 0;
 return 1;
}
static void plset(Pl*p,int v){
 for(int i=0;i<7;i++){ if(v) occ[p->row[i]] |= p->rowmask[i]; else occ[p->row[i]] &= ~p->rowmask[i]; }
}
/* random order buffer per cell */
static int dfs(int pos,int holes){
 nodes++;
 if(nodes>nodelimit) return 0;
 while(pos<CELLS && (occ[pos/N]>>(pos%N))&1ULL) pos++;
 if(pos>=CELLS){ 
   if(curpieces>bestn){ bestn=curpieces; memcpy(bestchosen,chosen,sizeof(int)*curpieces); memcpy(bestholepos,holepos,sizeof(int)*holes); bestnhole=holes;
     if(bestn>=solveto){ return 1; } }
   return 0;
 }
 /* try placements */
 int cnt=0; static int buf[256];
 for(int p=listhead[pos];p>=0;p=listnext[p]){
   Pl *q=&pl[p];
   if(plfit(q)){ if(cnt<256) buf[cnt++]=p; }
 }
 /* shuffle */
 for(int i=cnt-1;i>0;i--){int j=rnd()%(i+1); int t=buf[i];buf[i]=buf[j];buf[j]=t;}
 for(int i=0;i<cnt;i++){
   Pl*q=&pl[buf[i]];
   plset(q,1); chosen[curpieces++]=buf[i];
   if(dfs(pos+1,holes)) return 1;
   curpieces--; plset(q,0);
   if(nodes>nodelimit) return 0;
 }
 if(holes<HOLEB){
   occ[pos/N] |= 1ULL<<(pos%N); holepos[holes]=pos;
   if(dfs(pos+1,holes+1)) return 1;
   occ[pos/N] &= ~(1ULL<<(pos%N));
   if(nodes>nodelimit) return 0;
 }
 return 0;
}
static void save(const char*path){
 FILE*f=fopen(path,"w");
 for(int i=0;i<bestn;i++){ Pl*q=&pl[bestchosen[i]];
   for(int j=0;j<7;j++) fprintf(f,"%d %d%s",q->x[j],q->y[j], j==6?"\n":" ");
 }
 fclose(f);
}
int main(int argc,char**argv){
 int seed = argc>1?atoi(argv[1]):1;
 HOLEB = argc>2?atoi(argv[2]):4;
 solveto = argc>3?atoi(argv[3]):316;
 long long total = argc>4?atoll(argv[4]):200000000LL;
 genori(); genpl();
 rndstate=seed;
 bestn=0;
 clock_t t0=clock();
 int restart=0;
 while((double)(clock()-t0)/CLOCKS_PER_SEC < 60.0){
   restart++;
   memset(occ,0,sizeof(occ)); curpieces=0;
   nodes=0; nodelimit = total;
   rndstate = seed*7919 + restart*104729;
   dfs(0,0);
   if(bestn>0){ char buf[64]; sprintf(buf,"best_%d.txt",bestn); save(buf); save("current.txt"); }
   if(bestn>=solveto) break;
   if((double)(clock()-t0)/CLOCKS_PER_SEC > 55.0) break;
 }
 printf("best=%d restarts=%d\n",bestn,restart);
 save("current.txt");
 return 0;
}
