#include <stdio.h>
#include <string.h>
#include <stdlib.h>
int shapes[8][7][2]; int ns;
int W,H,occ[64*64],nplaced,target;
int solgrid[64*64]; int solp[100][7];
long long nodes;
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
int dfs(int cell){
  nodes++;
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
    for(int i=0;i<7;i++){occ[c[i]]=1;}
    for(int i=0;i<7;i++)solp[nplaced][i]=c[i];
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
  W=7;H=14;memset(occ,0,sizeof(occ));nplaced=0;target=14;
  int r=dfs(0);
  if(r!=1){printf("no torus tiling\n");return 1;}
  printf("torus 7x14 tiling, %d pieces\n",nplaced);
  for(int y=0;y<H;y++){for(int x=0;x<W;x++){int id=-1;for(int p=0;p<nplaced;p++)for(int i=0;i<7;i++)if(solp[p][i]==y*W+x)id=p;printf("%2d ",id);}printf("\n");}
  /* overlay on 47x47 */
  int B=47;
  int bestP=-1,bestdx=0,bestdy=0;
  int bestpcs[400][7];int bestcnt=0;
  for(int dx=0;dx<7;dx++)for(int dy=0;dy<14;dy++){
    int pcs[400][7];int cnt=0; int used[64*64];memset(used,0,sizeof(used));int bad=0;
    for(int i=-1;i<=7;i++)for(int j=-1;j<=5;j++)for(int p=0;p<nplaced;p++){
      int ok=1;int cc[7];
      for(int k=0;k<7;k++){int tx=solp[p][k]%W, ty=solp[p][k]/W;
        int ax=tx+i*7+dx, ay=ty+j*14+dy;
        if(ax<0||ax>=B||ay<0||ay>=B){ok=0;break;} cc[k]=ay*B+ax;}
      if(!ok)continue;
      for(int k=0;k<7;k++)if(used[cc[k]]){ok=0;break;}
      if(!ok)continue;
      for(int k=0;k<7;k++)used[cc[k]]=1;
      for(int k=0;k<7;k++)pcs[cnt][k]=cc[k];
      cnt++;
    }
    if(cnt>bestP){bestP=cnt;bestdx=dx;bestdy=dy;bestcnt=cnt;memcpy(bestpcs,pcs,sizeof(int)*7*cnt);}
  }
  printf("best overlay: pieces=%d at dx=%d dy=%d  (holes=%d)\n",bestP,bestdx,bestdy,2209-7*bestP);
  FILE*f=fopen("/work/seedpcs.txt","w");
  fprintf(f,"%d\n",bestcnt);
  for(int i=0;i<bestcnt;i++){for(int k=0;k<7;k++)fprintf(f,"%d %d ",bestpcs[i][k]%B,bestpcs[i][k]/B);fprintf(f,"\n");}
  fclose(f);
  return 0;
}
