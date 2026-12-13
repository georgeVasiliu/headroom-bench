#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define MAXW 64
int W,H;
unsigned char occ[MAXW*MAXW];
int np;
int px[8][7], py[8][7];
int cnt[8];

int norm(int *xs,int *ys,int n){
  int mx=1e9,my=1e9;
  for(int i=0;i<n;i++){if(xs[i]<mx)mx=xs[i];if(ys[i]<my)my=ys[i];}
  for(int i=0;i<n;i++){xs[i]-=mx;ys[i]-=my;}
  // sort
  for(int i=0;i<n;i++)for(int j=i+1;j<n;j++) if(xs[i]>xs[j]||(xs[i]==xs[j]&&ys[i]>ys[j])){int t=xs[i];xs[i]=xs[j];xs[j]=t;t=ys[i];ys[i]=ys[j];ys[j]=t;}
  return 0;
}
void addshape(int *xs,int *ys){
  int a[7],b[7]; for(int i=0;i<7;i++){a[i]=xs[i];b[i]=ys[i];}
  norm(a,b,7);
  for(int k=0;k<np;k++){int same=1;for(int i=0;i<7;i++) if(px[k][i]!=a[i]||py[k][i]!=b[i]) same=0; if(same)return;}
  for(int i=0;i<7;i++){px[np][i]=a[i];py[np][i]=b[i];}
  np++;
}
void gen(){
  int x0[7]={0,0,0,0,1,2,2}, y0[7]={0,1,2,3,1,0,1};
  int xs[7],ys[7];
  for(int r=0;r<4;r++){
    for(int f=0;f<2;f++){
      for(int i=0;i<7;i++){
        int x=x0[i],y=y0[i];
        if(f) x=-x;
        for(int t=0;t<r;t++){int nx=y,ny=-x;x=nx;y=ny;}
        xs[i]=x;ys[i]=y;
      }
      addshape(xs,ys);
    }
  }
  // also r rotation of mirrored; do mirror then rotations
  for(int r=0;r<4;r++){
      for(int i=0;i<7;i++){
        int x=-x0[i],y=y0[i];
        for(int t=0;t<r;t++){int nx=y,ny=-x;x=nx;y=ny;}
        xs[i]=x;ys[i]=y;
      }
      addshape(xs,ys);
  }
}

// placements list
int pcx[100000][7], pcy[100000][7];
int npl;
int firstopt[MAXW*MAXW][400]; int nopt[MAXW*MAXW];
long long nodes;

int dfs(){
  nodes++;
  int idx=-1;
  for(int i=0;i<W*H;i++) if(!occ[i]){idx=i;break;}
  if(idx<0) return 1;
  int x=idx%W,y=idx/W;
  for(int k=0;k<nopt[idx];k++){
    int p=firstopt[idx][k];
    int ok=1;
    for(int i=0;i<7;i++){ if(occ[pcy[p][i]*W+pcx[p][i]]){ok=0;break;} }
    if(!ok)continue;
    for(int i=0;i<7;i++) occ[pcy[p][i]*W+pcx[p][i]]=1;
    if(dfs()) return 1;
    for(int i=0;i<7;i++) occ[pcy[p][i]*W+pcx[p][i]]=0;
  }
  return 0;
}

int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]);
  gen();
  printf("orientations %d\n",np);
  npl=0;
  for(int i=0;i<W*H;i++)nopt[i]=0;
  for(int o=0;o<np;o++){
    int mw=0,mh=0; for(int i=0;i<7;i++){if(px[o][i]>mw)mw=px[o][i];if(py[o][i]>mh)mh=py[o][i];}
    for(int dx=0;dx+mw<W;dx++)for(int dy=0;dy+mh<H;dy++){
      int mn=1e9; int cx[7],cy[7];
      for(int i=0;i<7;i++){cx[i]=px[o][i]+dx;cy[i]=py[o][i]+dy;int id=cy[i]*W+cx[i];if(id<mn)mn=id;}
      for(int i=0;i<7;i++){pcx[npl][i]=cx[i];pcy[npl][i]=cy[i];}
      firstopt[mn][nopt[mn]++]=npl; npl++;
    }
  }
  memset(occ,0,W*H);
  nodes=0;
  int r=dfs();
  printf("tile %dx%d : %s nodes=%lld\n",W,H,r?"YES":"NO",nodes);
  return 0;
}
