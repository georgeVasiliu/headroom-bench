#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int W,H,NCELL;
#define MAXN 1200000
typedef struct{int l,r,u,d,c;} Node;
static Node nd[MAXN]; static int nn;
static int colsize[MAXN];
static int root;
static int sol[4000],nsol; static int best; static int bestsol[4000];
static long long nodes; static double tlimit; static clock_t t0; static int timedout;
static int nactive;
static FILE*out;
static void dump(){
  FILE*f=fopen("best_raw.txt","w");
  for(int i=0;i<best;i++){int r=bestsol[i];int first=r;int j=nd[r].r;while(1){int c=nd[j].c-1;fprintf(f,"%d %d ",c/H,c%H);j=nd[j].r;if(j==first)break;}fprintf(f,"\n");}
  fclose(f);
}
static void cover(int c){
  nd[nd[c].r].l=nd[c].l;nd[nd[c].l].r=nd[c].r;nactive--;
  for(int i=nd[c].d;i!=c;i=nd[i].d)for(int j=nd[i].r;j!=i;j=nd[j].r){nd[nd[j].d].u=nd[j].u;nd[nd[j].u].d=nd[j].d;colsize[nd[j].c]--;}
}
static void uncover(int c){
  for(int i=nd[c].u;i!=c;i=nd[i].u)for(int j=nd[i].l;j!=i;j=nd[j].l){nd[nd[j].d].u=j;nd[nd[j].u].d=j;colsize[nd[j].c]++;}
  nd[nd[c].r].l=c;nd[nd[c].l].r=c;nactive++;
}
static void rec(){
  if(nsol>best){best=nsol;memcpy(bestsol,sol,sizeof(int)*nsol);dump();}
  if((double)(clock()-t0)/CLOCKS_PER_SEC>tlimit){timedout=1;return;}
  if(nactive==0) return;
  if(nsol+nactive/7<=best) return;
  nodes++;
  int c=nd[root].r,bestc=1<<30;
  for(int j=nd[root].r;j!=root;j=nd[j].r) if(colsize[j]<bestc){bestc=colsize[j];c=j;if(bestc==0)break;}
  if(bestc==0){ cover(c); rec(); uncover(c); return; }
  for(int r=nd[c].d;r!=c;r=nd[r].d){
    sol[nsol++]=r;
    for(int j=nd[r].r;j!=r;j=nd[j].r) cover(nd[j].c);
    cover(nd[c].c);   /* c itself: it's in row r, so cover it too */
    rec();
    uncover(nd[c].c);
    for(int j=nd[r].l;j!=r;j=nd[j].l) uncover(nd[j].c);
    nsol--;
    if(timedout) return;
  }
  /* skip branch: leave cell c uncovered */
  cover(c); rec(); uncover(c);
}
int P0[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
static int sh[8][7][2]; static int ns;
int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]);tlimit=argc>3?atof(argv[3]):10.0;
  NCELL=W*H;
  int cur[7][2];for(int i=0;i<7;i++){cur[i][0]=P0[i][0];cur[i][1]=P0[i][1];}
  ns=0;
  for(int t=0;t<4;t++){
    int nx[7][2];for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];}
    memcpy(cur,nx,sizeof(cur));
    for(int refl=0;refl<2;refl++){
      int mnx=100,mny=100;int tmp[7][2];
      for(int i=0;i<7;i++){tmp[i][0]=refl?-cur[i][0]:cur[i][0];tmp[i][1]=cur[i][1];if(tmp[i][0]<mnx)mnx=tmp[i][0];if(tmp[i][1]<mny)mny=tmp[i][1];}
      for(int i=0;i<7;i++){tmp[i][0]-=mnx;tmp[i][1]-=mny;}
      int dup=0;
      for(int s=0;s<ns;s++){int cnt=0;for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(sh[s][i][0]==tmp[j][0]&&sh[s][i][1]==tmp[j][1])cnt++;if(cnt==7)dup=1;}
      if(!dup){for(int i=0;i<7;i++){sh[ns][i][0]=tmp[i][0];sh[ns][i][1]=tmp[i][1];}ns++;}
    }
  }
  /* columns 1..NCELL, root = 0 */
  root=0;
  for(int i=0;i<=NCELL;i++){nd[i].l=i-1;nd[i].r=i+1;nd[i].u=i;nd[i].d=i;nd[i].c=i;colsize[i]=0;}
  nd[0].l=NCELL;nd[NCELL].r=0;
  nactive=NCELL;
  nn=NCELL+1;
  int cs[7];
  for(int s=0;s<ns;s++){
    int mw=0,mh=0;for(int i=0;i<7;i++){if(sh[s][i][0]>mw)mw=sh[s][i][0];if(sh[s][i][1]>mh)mh=sh[s][i][1];}
    for(int dx=0;dx+mw<W;dx++)for(int dy=0;dy+mh<H;dy++){
      int first=nn;
      for(int i=0;i<7;i++){int c=1+(sh[s][i][0]+dx)*H+(sh[s][i][1]+dy);
        int x=nn++;nd[x].c=c;nd[x].u=nd[c].u;nd[x].d=c;nd[nd[c].u].d=x;nd[c].u=x;colsize[c]++;}
      for(int i=0;i<7;i++){int x=first+i;nd[x].r=(i==6)?first:x+1;nd[x].l=(i==0)?first+6:x-1;}
    }
  }
  fprintf(stderr,"rows=%d nodes_used=%d\n",(nn-NCELL-1)/7,nn);
  t0=clock();best=0;nsol=0;timedout=0;nodes=0;
  rec();
  printf("BEST %dx%d = %d (upper %d) %s nodes=%lld\n",W,H,best,(W*H)/7,timedout?"TIMEOUT":"DONE",nodes);
  return 0;
}
