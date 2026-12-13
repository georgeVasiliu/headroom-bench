#include <stdio.h>
#include <string.h>
#include <stdlib.h>
int W,H,ns;
int shapes[8][7][2];
int occ[64*64];
int nplaced,target;
long long nodes,LIM;
int cnt[64*64];
void build(void){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int seen[8][7][2]; ns=0;
  for(int r=0;r<4;r++)for(int refl=0;refl<2;refl++){
    int cur[7][2];
    for(int i=0;i<7;i++){int x=base[i][0],y=base[i][1];
      for(int k=0;k<r;k++){int t=x;x=y;y=-t;}
      if(refl)x=-x;cur[i][0]=x;cur[i][1]=y;}
    int mx=100,mn=100;for(int i=0;i<7;i++){if(cur[i][0]<mx)mx=cur[i][0];if(cur[i][1]<mn)mn=cur[i][1];}
    int n2[7][2];for(int i=0;i<7;i++){n2[i][0]=cur[i][0]-mx;n2[i][1]=cur[i][1]-mn;}
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(n2[j][0]<n2[i][0]||(n2[j][0]==n2[i][0]&&n2[j][1]<n2[i][1])){int a=n2[i][0],b=n2[i][1];n2[i][0]=n2[j][0];n2[i][1]=n2[j][1];n2[j][0]=a;n2[j][1]=b;}
    int dup=0;for(int s=0;s<ns;s++){int same=1;for(int i=0;i<7;i++)if(seen[s][i][0]!=n2[i][0]||seen[s][i][1]!=n2[i][1]){same=0;break;}if(same){dup=1;break;}}
    if(!dup){memcpy(seen[ns],n2,sizeof(n2));ns++;}
  }
  for(int s=0;s<ns;s++)for(int i=0;i<7;i++){shapes[s][i][0]=seen[s][i][0];shapes[s][i][1]=seen[s][i][1];}
}
int solgrid[64*64];
int dfs(int cell){
  nodes++; if(nodes>LIM)return -1;
  if(nplaced==target)return 1;
  while(cell<W*H&&occ[cell])cell++;
  if(cell>=W*H)return 0;
  int x=cell%W,y=cell/W;
  for(int s=0;s<ns;s++)for(int a=0;a<7;a++){
    int ox=shapes[s][a][0],oy=shapes[s][a][1],ok=1,c[7];
    for(int i=0;i<7;i++){int nx=((x+shapes[s][i][0]-ox)%W+W)%W, ny=((y+shapes[s][i][1]-oy)%H+H)%H;
      if(occ[ny*W+nx]){ok=0;break;}c[i]=ny*W+nx;}
    if(!ok)continue;
    {int dup=0;for(int i=0;i<7&&!dup;i++)for(int j=i+1;j<7;j++)if(c[i]==c[j]){dup=1;break;}if(dup)continue;}
    for(int i=0;i<7;i++){occ[c[i]]=1;solgrid[c[i]]=nplaced+1;}
    nplaced++;
    int r=dfs(cell+1);
    if(r!=0)return r;
    nplaced--;
    for(int i=0;i<7;i++)occ[c[i]]=0;
  }
  return 0;
}
int main(){
  build();
  LIM=50000000LL;
  for(int w=7;w<=7;w++)for(int h=7;h<=7;h++){
    if((w*h)%7)continue;
    W=w;H=h;memset(occ,0,sizeof(occ));nplaced=0;target=w*h/7;nodes=0;
    int r=dfs(0);
    printf("torus %dx%d -> %s nodes=%lld\n",w,h,r==1?"TILED":(r==-1?"TIMEOUT":"no"),nodes);
    fflush(stdout);
    if(r==1){printf("SOLUTION FOUND %dx%d\n",w,h);for(int y=0;y<h;y++){for(int x=0;x<w;x++)printf("%3d",solgrid[y*w+x]);printf("\n");}return 0;}
  }
  return 0;
}
