#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int W,H,NCELL;
#define MAXR 2000000
#define MAXN 3000000
typedef struct{int l,r,u,d,c;} Node;
static Node nd[MAXN]; static int nn;
static int colsize[MAXN];
static int cols;
static int sol[1000],nsol; static int found;
static long long nodes;
static double tlimit;
static clock_t t0;
static int bestsol[1000],bestn;
static void initcols(int n){cols=n;for(int i=0;i<=n;i++){nd[i].l=i-1;nd[i].r=i+1;nd[i].u=i;nd[i].d=i;nd[i].c=i;colsize[i]=0;}nd[0].l=n;nd[n].r=0;}
static void addrow(int*cs,int k){
  int first=nn;
  for(int i=0;i<k;i++){int c=cs[i];int x=nn++;nd[x].c=c;nd[x].u=nd[c].u;nd[x].d=c;nd[nd[c].u].d=x;nd[c].u=x;colsize[c]++;}
  for(int i=0;i<k;i++){int x=first+i;nd[x].r=(i==k-1)?first:x+1;nd[x].l=(i==0)?first+k-1:x-1;}
}
static void cover(int c){nd[nd[c].r].l=nd[c].l;nd[nd[c].l].r=nd[c].r;for(int i=nd[c].d;i!=c;i=nd[i].d)for(int j=nd[i].r;j!=i;j=nd[j].r){nd[nd[j].d].u=nd[j].u;nd[nd[j].u].d=nd[j].d;colsize[nd[j].c]--;}}
static void uncover(int c){for(int i=nd[c].u;i!=c;i=nd[i].u)for(int j=nd[i].l;j!=i;j=nd[j].l){nd[nd[j].d].u=j;nd[nd[j].u].d=j;colsize[nd[j].c]++;}nd[nd[c].r].l=c;nd[nd[c].l].r=c;}
static int search(){
  if(nd[0].r==0){ if(nsol>bestn){bestn=nsol;memcpy(bestsol,sol,sizeof(int)*nsol);} found=1; return 1;}
  nodes++;
  if((nodes&0xFFFFF)==0 && ((double)(clock()-t0)/CLOCKS_PER_SEC)>tlimit) return 2;
  int c=nd[0].r,best=1<<30;
  for(int j=nd[0].r;j!=0;j=nd[j].r) if(colsize[j]<best){best=colsize[j];c=j;if(best==0)break;}
  
  if(best==0) return 0;
  cover(c);
  for(int r=nd[c].d;r!=c;r=nd[r].d){
    sol[nsol++]=r;
    for(int j=nd[r].r;j!=r;j=nd[j].r) cover(nd[j].c);
    int res=search();
    for(int j=nd[r].l;j!=r;j=nd[j].l) uncover(nd[j].c);
    nsol--;
    if(res==1) {uncover(c); return 1;}
    if(res==2) {uncover(c); return 2;}
  }
  uncover(c); return 0;
}
int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]); tlimit=argc>3?atof(argv[3]):10.0;
  NCELL=W*H;
  // orientations
  int sh[8][7][2];int ns=0;
  int cur[7][2];for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}
  for(int t=0;t<4;t++){
    int nx[7][2];for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];}
    memcpy(cur,nx,sizeof(cur));
    for(int refl=0;refl<2;refl++){
      int mnx=100,mny=100;int tmp[7][2];
      for(int i=0;i<7;i++){tmp[i][0]=refl?-cur[i][0]:cur[i][0];tmp[i][1]=cur[i][1];if(tmp[i][0]<mnx)mnx=tmp[i][0];if(tmp[i][1]<mny)mny=tmp[i][1];}
      for(int i=0;i<7;i++){tmp[i][0]-=mnx;tmp[i][1]-=mny;}
      int dup=0;
      for(int s=0;s<ns;s++){int ok=1;for(int i=0;i<7;i++)if(sh[s][i][0]!=tmp[i][0]||sh[s][i][1]!=tmp[i][1])ok=0;if(ok)dup=1;}
      // need canonical: sort cells? orientations may list cells in different order; compare as sets
      int dup2=0;
      for(int s=0;s<ns;s++){
        int cnt=0;for(int i=0;i<7;i++)for(int j=0;j<7;j++)if(sh[s][i][0]==tmp[j][0]&&sh[s][i][1]==tmp[j][1])cnt++;
        if(cnt==7)dup2=1;
      }
      if(!dup2){for(int i=0;i<7;i++){sh[ns][i][0]=tmp[i][0];sh[ns][i][1]=tmp[i][1];}ns++;}
    }
  }
  fprintf(stderr,"orientations: %d\n",ns);
  initcols(NCELL); nn=NCELL+1;
  int cs[7];
  for(int s=0;s<ns;s++){
    int mw=0,mh=0;for(int i=0;i<7;i++){if(sh[s][i][0]>mw)mw=sh[s][i][0];if(sh[s][i][1]>mh)mh=sh[s][i][1];}
    for(int dx=0;dx<W;dx++)for(int dy=0;dy<H;dy++){
      int ok=1;int seen[7];
      for(int i=0;i<7;i++){int xx=(sh[s][i][0]+dx)%W;int yy=(sh[s][i][1]+dy)%H;seen[i]=xx*H+yy;}
      for(int i=0;i<7&&ok;i++)for(int j=0;j<i;j++)if(seen[i]==seen[j])ok=0;
      if(!ok)continue;
      for(int i=0;i<7;i++)cs[i]=1+seen[i];
      addrow(cs,7);
    }
  }
  fprintf(stderr,"rows: %d\n",(nn-NCELL-1)/7);
  t0=clock(); nsol=0; bestn=0; found=0;
  for(int i=0;i<NCELL;i++) ;
  int r=search();
  if(r==1){printf("TILE %dx%d pieces=%d\n",W,H,bestn);
    // print
    for(int i=0;i<bestn;i++){int rr=bestsol[i];int cnt=0;for(int j=nd[rr].r;j!=rr;j=nd[j].r){int c=nd[j].c;printf("%d %d ",(c-1)/H,(c-1)%H);cnt++;}printf("\n");}
  } else printf("NONE %dx%d (r=%d nodes=%lld)\n",W,H,r,nodes);
  return 0;
}
