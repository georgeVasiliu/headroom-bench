#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define N 47
#define CELLS (N*N)
#define MAXP 400
typedef struct { uint64_t rowmask[7]; int row[7]; int x[7],y[7]; } Pl;
static Pl *pl; static int npl=0; static int *listhead,*listnext;
static int ori[8][7][2]; static int nori;
static int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static uint64_t occ[N];
static int chosen[MAXP]; static int npieces=0;
static int bestn=0; static int best[ MAXP][7][2];
static int rndstate; static inline int rnd(){rndstate=rndstate*1103515245+12345;return (rndstate>>8)&0x7fffffff;}
static long long nodes,nodelimit; static int HOLEB=4;
static double tlimit; static clock_t t0;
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
   Pl*p=&pl[npl];
   for(int i=0;i<7;i++){int x=ori[s][i][0]+dx,y=ori[s][i][1]+dy;p->x[i]=x;p->y[i]=y;p->row[i]=y;p->rowmask[i]=1ULL<<x;}
   for(int i=0;i<7;i++){int cc=p->y[i]*N+p->x[i];listnext[npl]=listhead[cc];listhead[cc]=npl;}
   npl++;
  }
 }
}
static inline int fits(Pl*p){for(int i=0;i<7;i++)if(occ[p->row[i]]&p->rowmask[i])return 0;return 1;}
static inline void setocc(Pl*p,int v){for(int i=0;i<7;i++){if(v)occ[p->row[i]]|=p->rowmask[i];else occ[p->row[i]]&=~p->rowmask[i];}}
static void savebest(){
 FILE*f=fopen("solution.txt","w");
 for(int i=0;i<bestn;i++)for(int j=0;j<7;j++)fprintf(f,"%d %d%s",best[i][j][0],best[i][j][1],j==6?"\n":" ");
 fclose(f);
}
static int buf[64];
static void dfs(int holes){
 nodes++;
 if(npieces>bestn){bestn=npieces;
   for(int i=0;i<npieces;i++){Pl*q=&pl[chosen[i]];for(int j=0;j<7;j++){best[i][j][0]=q->x[j];best[i][j][1]=q->y[j];}}
   savebest(); }
 if(nodes>nodelimit) return;
 /* choose min-count cell */
 int bestc=-1,bc=1000;
 for(int c=0;c<CELLS;c++){
   if((occ[c/N]>>(c%N))&1ULL) continue;
   int cnt=0;
   for(int p=listhead[c];p>=0;p=listnext[p]){ if(fits(&pl[p])){cnt++; if(cnt>=bc)break;} }
   if(holes<HOLEB) cnt++;
   if(cnt<bc){bc=cnt;bestc=c; if(bc<=1)break;}
 }
 if(bestc<0) return; /* full board covered */
 if(bc==0) return;
 int cnt=0; int tmp[64];
 for(int p=listhead[bestc];p>=0;p=listnext[p]) if(fits(&pl[p])){ if(cnt<64) tmp[cnt++]=p; }
 for(int i=cnt-1;i>0;i--){int j=rnd()%(i+1);int t=tmp[i];tmp[i]=tmp[j];tmp[j]=t;}
 for(int i=0;i<cnt;i++){
   Pl*q=&pl[tmp[i]]; setocc(q,1); chosen[npieces++]=tmp[i];
   dfs(holes);
   npieces--; setocc(q,0);
   if(nodes>nodelimit) return;
 }
 if(holes<HOLEB){
   occ[bestc/N]|=1ULL<<(bestc%N);
   dfs(holes+1);
   occ[bestc/N]&=~(1ULL<<(bestc%N));
 }
}
int main(int argc,char**argv){
 int seed=argc>1?atoi(argv[1]):1;
 tlimit=argc>2?atof(argv[2]):20.0;
 nodelimit=argc>3?atoll(argv[3]):2000000000LL;
 genori(); genpl(); rndstate=seed*7717+3; t0=clock();
 int restart=0;
 while((double)(clock()-t0)/CLOCKS_PER_SEC<tlimit){
   restart++;
   memset(occ,0,sizeof(occ)); npieces=0; nodes=0;
   rndstate=seed*7717+restart*99991;
   dfs(0);
   printf("restart %d best=%d nodes=%lld\n",restart,bestn,nodes); fflush(stdout);
 }
 printf("final best=%d\n",bestn);
 savebest();
 return 0;
}
