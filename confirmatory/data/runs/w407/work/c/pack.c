#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#define MAXC 64
static int W,H;
int np; int px[8][7], py[8][7];
void norm(int*xs,int*ys){int mx=1e9,my=1e9;for(int i=0;i<7;i++){if(xs[i]<mx)mx=xs[i];if(ys[i]<my)my=ys[i];}
 for(int i=0;i<7;i++){xs[i]-=mx;ys[i]-=my;}
 for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(xs[i]>xs[j]||(xs[i]==xs[j]&&ys[i]>ys[j])){int t=xs[i];xs[i]=xs[j];xs[j]=t;t=ys[i];ys[i]=ys[j];ys[j]=t;}}
void addshape(int*xs,int*ys){int a[7],b[7];for(int i=0;i<7;i++){a[i]=xs[i];b[i]=ys[i];}norm(a,b);
 for(int k=0;k<np;k++){int s=1;for(int i=0;i<7;i++)if(px[k][i]!=a[i]||py[k][i]!=b[i])s=0;if(s)return;}
 for(int i=0;i<7;i++){px[np][i]=a[i];py[np][i]=b[i];}np++;}
void gen(){int x0[7]={0,0,0,0,1,2,2},y0[7]={0,1,2,3,1,0,1};int xs[7],ys[7];
 for(int f=0;f<2;f++)for(int r=0;r<4;r++){for(int i=0;i<7;i++){int x=f?-x0[i]:x0[i],y=y0[i];for(int t=0;t<r;t++){int nx=y,ny=-x;x=nx;y=ny;}xs[i]=x;ys[i]=y;}addshape(xs,ys);}}

int npl;
typedef struct{int r[7];uint64_t m[7];}PL;
PL pl[400000];
int *optstart,*optlist,*optcnt;
uint64_t occ[MAXC];
int fullmask;
int best; int bestlist[400]; int curlist[400]; int curcnt;
long long nodes, nodelimit;
double t0;
int timed_out;

static inline double now(){struct timespec ts;clock_gettime(CLOCK_MONOTONIC,&ts);return ts.tv_sec+1e-9*ts.tv_nsec;}

int cellrow[MAXC*MAXC]; // row of cell index

// free cells count in region [i..W*H)
int freecount(int startcell){
  int c=0;
  for(int i=startcell;i<W*H;i++){int r=i/W,b=i%W; if(!((occ[r]>>b)&1))c++;}
  return c;
}

int dfs(int startcell){
  nodes++;
  if((nodes&1023)==0){ if(now()-t0>nodelimit){timed_out=1;return 0;} }
  int idx=-1;
  for(int i=startcell;i<W*H;i++){int r=i/W,b=i%W;if(!((occ[r]>>b)&1)){idx=i;break;}}
  if(idx<0){ if(curcnt>best){best=curcnt;memcpy(bestlist,curlist,sizeof(int)*curcnt);} return 1; }
  // upper bound
  int freec=freecount(idx);
  if(curcnt+freec/7<=best) return 0;
  int x=idx%W,y=idx/W;
  for(int k=0;k<optcnt[idx];k++){
    int p=optlist[optstart[idx]+k];
    int ok=1;
    for(int i=0;i<7;i++){ if(occ[pl[p].r[i]]&pl[p].m[i]){ok=0;break;} }
    if(!ok)continue;
    for(int i=0;i<7;i++) occ[pl[p].r[i]]|=pl[p].m[i];
    curlist[curcnt++]=p;
    dfs(idx+1);
    curcnt--;
    for(int i=0;i<7;i++) occ[pl[p].r[i]]&=~pl[p].m[i];
    if(timed_out)return 0;
  }
  // hole: mark cell as hole by occupying it (use a separate hole bit? simpler: set bit, remember to clear)
  occ[y]|=1ULL<<x;
  dfs(idx+1);
  occ[y]&=~(1ULL<<x);
  return 0;
}

int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]); nodelimit=argc>3?atof(argv[3]):60.0;
  gen();
  npl=0;
  for(int o=0;o<np;o++){int mw=0,mh=0;for(int i=0;i<7;i++){if(px[o][i]>mw)mw=px[o][i];if(py[o][i]>mh)mh=py[o][i];}
    for(int dx=0;dx+mw<W;dx++)for(int dy=0;dy+mh<H;dy++){
      int mn=1e9;for(int i=0;i<7;i++){int id=(py[o][i]+dy)*W+px[o][i]+dx;if(id<mn)mn=id;}
      for(int i=0;i<7;i++){int xx=px[o][i]+dx,yy=py[o][i]+dy;pl[npl].r[i]=yy;pl[npl].m[i]=1ULL<<xx;}
      // store first cell in opt list later
      npl++;
      if(npl>=400000){printf("too many\n");return 1;}
    }
  }
  // rebuild with min cell: need to recompute; do it properly
  npl=0;
  static int mincell[400000];
  for(int o=0;o<np;o++){int mw=0,mh=0;for(int i=0;i<7;i++){if(px[o][i]>mw)mw=px[o][i];if(py[o][i]>mh)mh=py[o][i];}
    for(int dx=0;dx+mw<W;dx++)for(int dy=0;dy+mh<H;dy++){
      int mn=1e9;
      for(int i=0;i<7;i++){int xx=px[o][i]+dx,yy=py[o][i]+dy;pl[npl].r[i]=yy;pl[npl].m[i]=1ULL<<xx;int id=yy*W+xx;if(id<mn)mn=id;}
      mincell[npl]=mn;npl++;
    }}
  optcnt=calloc(W*H,sizeof(int));
  for(int p=0;p<npl;p++)optcnt[mincell[p]]++;
  optstart=malloc(sizeof(int)*(W*H+1));int s=0;for(int i=0;i<W*H;i++){optstart[i]=s;s+=optcnt[i];}optstart[W*H]=s;
  optlist=malloc(sizeof(int)*s);int*fill=calloc(W*H,sizeof(int));
  for(int p=0;p<npl;p++){int c=mincell[p];optlist[optstart[c]+fill[c]++]=p;}
  memset(occ,0,sizeof(occ));best=0;curcnt=0;nodes=0;timed_out=0;
  t0=now();
  dfs(0);
  printf("W=%d H=%d best=%d nodes=%lld timedout=%d time=%.2f\n",W,H,best,nodes,timed_out,now()-t0);
  FILE*f=fopen("/work/pack_best.txt","w");
  for(int i=0;i<best;i++){for(int j=0;j<7;j++){int r=pl[bestlist[i]].r[j];uint64_t m=pl[bestlist[i]].m[j];int x=__builtin_ctzll(m);fprintf(f,"%d %d ",x,r);}fprintf(f,"\n");}
  fclose(f);
  return 0;
}
