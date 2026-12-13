#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#define N 47
static int W=N,H=N;
int np;
int px[8][7], py[8][7];
void norm(int *xs,int *ys){int mx=1e9,my=1e9;
  for(int i=0;i<7;i++){if(xs[i]<mx)mx=xs[i];if(ys[i]<my)my=ys[i];}
  for(int i=0;i<7;i++){xs[i]-=mx;ys[i]-=my;}
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(xs[i]>xs[j]||(xs[i]==xs[j]&&ys[i]>ys[j])){int t=xs[i];xs[i]=xs[j];xs[j]=t;t=ys[i];ys[i]=ys[j];ys[j]=t;}}
void addshape(int *xs,int *ys){int a[7],b[7];for(int i=0;i<7;i++){a[i]=xs[i];b[i]=ys[i];}norm(a,b);
  for(int k=0;k<np;k++){int s=1;for(int i=0;i<7;i++)if(px[k][i]!=a[i]||py[k][i]!=b[i])s=0;if(s)return;}
  for(int i=0;i<7;i++){px[np][i]=a[i];py[np][i]=b[i];}np++;}
void gen(){int x0[7]={0,0,0,0,1,2,2},y0[7]={0,1,2,3,1,0,1};int xs[7],ys[7];
 for(int f=0;f<2;f++)for(int r=0;r<4;r++){for(int i=0;i<7;i++){int x=f?-x0[i]:x0[i],y=y0[i];for(int t=0;t<r;t++){int nx=y,ny=-x;x=nx;y=ny;}xs[i]=x;ys[i]=y;}addshape(xs,ys);}}

static int (*PC)[7],(*PR)[7]; // cell x,y for each placement
int npl;
int *optstart, *optlist, *optcnt;

static inline uint64_t rnd(uint64_t *s){uint64_t x=*s;x^=x<<13;x^=x>>7;x^=x<<17;*s=x;return x;}

int cellof[8][7];
int main(int argc,char**argv){
  int iters=atoi(argv[1]); uint64_t seed=argc>2?strtoull(argv[2],0,10):12345;
  gen();
  int cap=200000;
  PC=malloc(sizeof(int)*7*cap);PR=malloc(sizeof(int)*7*cap);
  npl=0;
  for(int o=0;o<np;o++){
    int mw=0,mh=0;for(int i=0;i<7;i++){if(px[o][i]>mw)mw=px[o][i];if(py[o][i]>mh)mh=py[o][i];}
    for(int dx=0;dx+mw<W;dx++)for(int dy=0;dy+mh<H;dy++){
      for(int i=0;i<7;i++){PC[npl][i]=px[o][i]+dx;PR[npl][i]=py[o][i]+dy;}
      npl++;
    }
  }
  // for each cell, list of placements
  optcnt=calloc(W*H,sizeof(int));
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++)optcnt[PR[p][i]*W+PC[p][i]]++;
  optstart=malloc(sizeof(int)*(W*H+1));int s=0;for(int i=0;i<W*H;i++){optstart[i]=s;s+=optcnt[i];}optstart[W*H]=s;
  optlist=malloc(sizeof(int)*s);
  int *fill=calloc(W*H,sizeof(int));
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++){int c=PR[p][i]*W+PC[p][i];optlist[optstart[c]+fill[c]++]=p;}
  unsigned char occ[N*N];
  int best=0;
  for(int it=0;it<iters;it++){
    memset(occ,0,N*N);
    int cnt=0;
    for(int c=0;c<N*N;c++){
      if(occ[c])continue;
      // gather feasible
      int cand[64];int nc=0;
      int st=optstart[c],en=st+optcnt[c];
      for(int k=st;k<en;k++){int p=optlist[k];int ok=1;
        for(int i=0;i<7;i++)if(occ[PR[p][i]*W+PC[p][i]]){ok=0;break;}
        if(ok)cand[nc++]=p;}
      if(nc){int p=cand[rnd(&seed)%nc];
        for(int i=0;i<7;i++)occ[PR[p][i]*W+PC[p][i]]=1;cnt++;}
    }
    if(cnt>best){best=cnt;printf("it %d best %d\n",it,best);fflush(stdout);}
  }
  printf("FINAL %d\n",best);
  return 0;
}
