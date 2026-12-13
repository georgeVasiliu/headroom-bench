#include <stdio.h>
#include <string.h>
#include <stdlib.h>
int W,H;
int shapes[8][7][2];
int ns;
int occ[64*64];
int best, nplaced;
int empties;
long long nodes;
void build(void){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int seen[8][7][2]; ns=0;
  for(int r=0;r<4;r++)for(int refl=0;refl<2;refl++){
    int cur[7][2];
    for(int i=0;i<7;i++){int x=base[i][0],y=base[i][1];
      for(int k=0;k<r;k++){int t=x;x=y;y=-t;}
      if(refl)x=-x; cur[i][0]=x;cur[i][1]=y;}
    int mx=100,mn=100;for(int i=0;i<7;i++){if(cur[i][0]<mx)mx=cur[i][0];if(cur[i][1]<mn)mn=cur[i][1];}
    int n2[7][2];for(int i=0;i<7;i++){n2[i][0]=cur[i][0]-mx;n2[i][1]=cur[i][1]-mn;}
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(n2[j][0]<n2[i][0]||(n2[j][0]==n2[i][0]&&n2[j][1]<n2[i][1])){int a=n2[i][0],b=n2[i][1];n2[i][0]=n2[j][0];n2[i][1]=n2[j][1];n2[j][0]=a;n2[j][1]=b;}
    int dup=0;for(int s=0;s<ns;s++){int same=1;for(int i=0;i<7;i++)if(seen[s][i][0]!=n2[i][0]||seen[s][i][1]!=n2[i][1]){same=0;break;}if(same){dup=1;break;}}
    if(!dup){memcpy(seen[ns],n2,sizeof(n2));ns++;}
  }
  for(int s=0;s<ns;s++)for(int i=0;i<7;i++){shapes[s][i][0]=seen[s][i][0];shapes[s][i][1]=seen[s][i][1];}
}
int cellslist[64*64];
void dfs(int idx){
  nodes++;
  if(nplaced+(empties)/7 <= best) return;  // can't beat best
  if(idx>=W*H){ if(nplaced>best){best=nplaced;printf("  best=%d\n",best);fflush(stdout);} return; }
  if(occ[idx]){ dfs(idx+1); return; }
  int x=idx%W,y=idx/W;
  // try placing
  for(int s=0;s<ns;s++)for(int a=0;a<7;a++){
    int ox=shapes[s][a][0],oy=shapes[s][a][1],ok=1,c[7];
    for(int i=0;i<7;i++){int nx=x+shapes[s][i][0]-ox,ny=y+shapes[s][i][1]-oy;
      if(nx<0||nx>=W||ny<0||ny>=H||occ[ny*W+nx]){ok=0;break;} c[i]=ny*W+nx;}
    if(!ok)continue;
    for(int i=0;i<7;i++)occ[c[i]]=1;
    nplaced++;empties-=7;
    dfs(idx+1);
    empties+=7;nplaced--;
    for(int i=0;i<7;i++)occ[c[i]]=0;
  }
  // leave cell empty
  empties--;
  dfs(idx+1);
  empties++;
}
int main(int argc,char**argv){
  build();
  int dims[][2]={{7,7},{7,8},{8,8},{7,14},{9,7},{10,10},{11,7},{14,7},{13,7},{8,14},{16,7}};
  for(int k=0;k<11;k++){
    W=dims[k][0];H=dims[k][1];
    memset(occ,0,sizeof(occ));best=0;nplaced=0;empties=W*H;nodes=0;
    printf("board %dx%d\n",W,H);
    dfs(0);
    printf("=> max pieces in %dx%d = %d (of %d) nodes=%lld\n",W,H,best,W*H/7,nodes);
    fflush(stdout);
  }
  return 0;
}
