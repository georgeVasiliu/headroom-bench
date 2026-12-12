#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static const int PX[7]={0,0,0,0,1,2,2}, PY[7]={0,1,2,3,1,0,1};
int no; int shp[8][7][2];
int W,H;
int NC,npl;
#define MAXC 2000
#define MAXP 8000
int plc[MAXP][7];
int *cellpl[MAXC]; int cellcnt[MAXC]; int buf[MAXC][600];
int used[MAXC]; int sol[MAXP]; int nsol; long long nodes,limit;
void setup(){
  int cur[7][2],t; int seen[8][7][2]; int nseen=0;
  for(int i=0;i<7;i++){cur[i][0]=PX[i];cur[i][1]=PY[i];}
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){t=cur[i][0];cur[i][0]=cur[i][1];cur[i][1]=-t;}
    for(int mir=0;mir<2;mir++){
      int c2[7][2];
      for(int i=0;i<7;i++){c2[i][0]=mir?-cur[i][0]:cur[i][0];c2[i][1]=cur[i][1];}
      int mnx=1000,mny=1000;
      for(int i=0;i<7;i++){if(c2[i][0]<mnx)mnx=c2[i][0];if(c2[i][1]<mny)mny=c2[i][1];}
      int nm[7][2];
      for(int i=0;i<7;i++){nm[i][0]=c2[i][0]-mnx;nm[i][1]=c2[i][1]-mny;}
      for(int i=0;i<6;i++)for(int j=i+1;j<7;j++) if(nm[j][0]<nm[i][0]||(nm[j][0]==nm[i][0]&&nm[j][1]<nm[i][1])){
        t=nm[i][0];nm[i][0]=nm[j][0];nm[j][0]=t;t=nm[i][1];nm[i][1]=nm[j][1];nm[j][1]=t;}
      int dup=0;
      for(int k=0;k<nseen;k++){int s=1;for(int i=0;i<7;i++)if(seen[k][i][0]!=nm[i][0]||seen[k][i][1]!=nm[i][1]){s=0;break;}if(s){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){seen[nseen][i][0]=nm[i][0];seen[nseen][i][1]=nm[i][1];}nseen++;}
    }
  }
  no=nseen;
  for(int k=0;k<no;k++)for(int i=0;i<7;i++){shp[k][i][0]=seen[k][i][0];shp[k][i][1]=seen[k][i][1];}
  NC=W*H; npl=0;
  for(int k=0;k<no;k++){
    int mw=0,mh=0;
    for(int i=0;i<7;i++){if(shp[k][i][0]>mw)mw=shp[k][i][0];if(shp[k][i][1]>mh)mh=shp[k][i][1];}
    for(int dy=0;dy<H;dy++)for(int dx=0;dx<W;dx++){
      for(int i=0;i<7;i++){int x=(dx+shp[k][i][0])%W,y=(dy+shp[k][i][1])%H; plc[npl][i]=y*W+x;}
      int ok=1;
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(plc[npl][i]==plc[npl][j])ok=0;
      if(!ok) continue;
      for(int i=0;i<6;i++)for(int j=i+1;j<7;j++) if(plc[npl][j]<plc[npl][i]){t=plc[npl][i];plc[npl][i]=plc[npl][j];plc[npl][j]=t;}
      npl++;
    }
  }
  for(int i=0;i<NC;i++){cellcnt[i]=0;cellpl[i]=buf[i];}
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++){int c=plc[p][i];cellpl[c][cellcnt[c]++]=p;}
}
int dfs(int depth){
  if(nodes++>limit) return -1;
  int bc=-1,bv=1<<30;
  for(int c=0;c<NC;c++) if(!used[c]){ int v=0;
     for(int q=0;q<cellcnt[c];q++){int p=cellpl[c][q];int ok=1;for(int j=0;j<7;j++)if(used[plc[p][j]]){ok=0;break;} if(ok)v++;}
     if(v==0) return 0;
     if(v<bv){bv=v;bc=c; if(bv==1)break;}
  }
  if(bc<0) return 1;
  for(int q=0;q<cellcnt[bc];q++){
    int p=cellpl[bc][q]; int ok=1;
    for(int j=0;j<7;j++) if(used[plc[p][j]]){ok=0;break;}
    if(!ok) continue;
    for(int j=0;j<7;j++) used[plc[p][j]]=1;
    sol[depth]=p;
    int r=dfs(depth+1);
    if(r==1) return 1;
    for(int j=0;j<7;j++) used[plc[p][j]]=0;
    if(r<0) return -1;
  }
  return 0;
}
int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]);limit=atoll(argv[3]);
  setup();
  memset(used,0,sizeof(int)*NC); nodes=0;
  int r=dfs(0);
  if(r!=1){printf("no tiling\n");return 0;}
  /* print fundamental tiling as offsets */
  int n=NC/7;
  printf("tiling of %dx%d torus with %d pieces\n",W,H,n);
  for(int i=0;i<n;i++){
    int p=sol[i];
    /* recover shape+offset: find orientation */
    int mw=0,mh=0; int k=-1;
    /* recompute: find matching shape and offset */
    int c0=plc[p][0]; int x0=c0%W,y0=c0/W;
    for(int kk=0;kk<no&&k<0;kk++){
      int s0x=shp[kk][0][0],s0y=shp[kk][0][1];
      /* assume shape cell0 at (x0,y0) */
      int dx=((x0-s0x)%W+W)%W, dy=((y0-s0y)%H+H)%H;
      int ok=1;
      for(int j=0;j<7;j++){int x=(dx+shp[kk][j][0])%W,y=(dy+shp[kk][j][1])%H; if(y*W+x!=plc[p][j]){ok=0;break;}}
      if(ok)k=kk;
    }
    /* brute force search offset */
    int fo=-1,fdx=0,fdy=0;
    for(int kk=0;kk<no&&fo<0;kk++)for(int dy=0;dy<H&&fo<0;dy++)for(int dx=0;dx<W&&fo<0;dx++){
      int ok=1;
      for(int j=0;j<7;j++){int x=(dx+shp[kk][j][0])%W,y=(dy+shp[kk][j][1])%H; if(y*W+x!=plc[p][j]){ok=0;break;}}
      if(ok){fo=kk;fdx=dx;fdy=dy;}
    }
    printf("piece %d:",i); for(int j=0;j<7;j++){int c=plc[p][j]; printf(" (%d,%d)",c%W,c/W);} printf("\n");
  }
  return 0;
}
