#include <stdio.h>
#include <stdlib.h>
int W=14,H=14;
int main(){
  /* count placements per cell for a few cells, replicate generation */
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int shapes[8][7][2]; int ns=0; int cur[7][2];
  for(int t=0;t<7;t++){cur[t][0]=base[t][0];cur[t][1]=base[t][1];}
  for(int r=0;r<4;r++){
    int nx[7][2];
    for(int t=0;t<7;t++){nx[t][0]=cur[t][1];nx[t][1]=-cur[t][0];}
    for(int t=0;t<7;t++){cur[t][0]=nx[t][0];cur[t][1]=nx[t][1];}
    for(int f=0;f<2;f++){
      int s[7][2];
      for(int t=0;t<7;t++){ s[t][0]= f? -cur[t][0]:cur[t][0]; s[t][1]=cur[t][1]; }
      int mx=0,my=0; for(int t=0;t<7;t++){ if(s[t][0]<mx)mx=s[t][0]; if(s[t][1]<my)my=s[t][1]; }
      for(int t=0;t<7;t++){ s[t][0]-=mx; s[t][1]-=my; }
      int dup=0;
      for(int u=0;u<ns && !dup;u++){ int used[7]={0}; int ok=1;
        for(int t=0;t<7;t++){ int f2=0; for(int v=0;v<7;v++) if(!used[v]&&shapes[u][v][0]==s[t][0]&&shapes[u][v][1]==s[t][1]){used[v]=1;f2=1;break;} if(!f2){ok=0;break;} }
        if(ok) dup=1; }
      if(!dup){ for(int t=0;t<7;t++){shapes[ns][t][0]=s[t][0];shapes[ns][t][1]=s[t][1];} ns++; }
    }
  }
  printf("ns=%d\n",ns);
  int cnt[200]={0}; int tot=0;
  for(int si=0;si<ns;si++)for(int oy=0;oy<H;oy++)for(int ox=0;ox<W;ox++){
    int idx[7]; int ok=1;
    for(int t=0;t<7;t++){int x=ox+shapes[si][t][0],y=oy+shapes[si][t][1]; if(x<0||x>=W||y<0||y>=H){ok=0;break;} idx[t]=y*W+x;}
    if(!ok)continue;
    int mn=idx[0]; for(int t=1;t<7;t++) if(idx[t]<mn)mn=idx[t];
    cnt[mn]++; tot++;
  }
  printf("total placements=%d cnt[0]=%d cnt[1]=%d cnt[2]=%d\n",tot,cnt[0],cnt[1],cnt[2]);
  return 0;
}
