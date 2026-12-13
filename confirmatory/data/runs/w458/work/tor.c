#include <stdio.h>
#include <string.h>
#include <stdlib.h>
int N,M; int g[64][64];
int shapes[8][7][2]; int nsh;
long long nodes, nodeLimit;
int PS=7;
void genshapes(int P[7][2],int n){
  int cur[7][2]; memcpy(cur,P,sizeof(int)*14); nsh=0;
  for(int r=0;r<4;r++){
    for(int f=0;f<2;f++){
      int t[7][2];
      for(int i=0;i<n;i++){t[i][0]=f?-cur[i][0]:cur[i][0];t[i][1]=cur[i][1];}
      int mx=99,my=99;for(int i=0;i<n;i++){if(t[i][0]<mx)mx=t[i][0];if(t[i][1]<my)my=t[i][1];}
      for(int i=0;i<n;i++){t[i][0]-=mx;t[i][1]-=my;}
      for(int i=0;i<n;i++)for(int j=i+1;j<n;j++) if(t[i][0]>t[j][0]||(t[i][0]==t[j][0]&&t[i][1]>t[j][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
      int dup=0;
      for(int s=0;s<nsh;s++){int same=1;for(int i=0;i<n;i++) if(shapes[s][i][0]!=t[i][0]||shapes[s][i][1]!=t[i][1]){same=0;break;} if(same){dup=1;break;}}
      if(!dup){memcpy(shapes[nsh],t,sizeof(int)*14);nsh++;}
    }
    int t2[7][2];for(int i=0;i<n;i++){t2[i][0]=cur[i][1];t2[i][1]=-cur[i][0];}
    memcpy(cur,t2,sizeof(int)*14);
  }
}
int dfs(){
  int cx=-1,cy=-1;
  for(int y=0;y<M&&cx<0;y++)for(int x=0;x<N;x++) if(!g[x][y]){cx=x;cy=y;break;}
  if(cx<0) return 1;
  if(++nodes>nodeLimit) return 0;
  for(int s=0;s<nsh;s++)for(int k=0;k<PS;k++){
    int ox=cx-shapes[s][k][0], oy=cy-shapes[s][k][1];
    int used[7]; int ok=1;
    for(int i=0;i<PS;i++){
      int px=((ox+shapes[s][i][0])%N+N)%N, py=((oy+shapes[s][i][1])%M+M)%M;
      if(g[px][py]){ok=0;break;}
      for(int j=0;j<i;j++){int qx=((ox+shapes[s][j][0])%N+N)%N, qy=((oy+shapes[s][j][1])%M+M)%M; if(qx==px&&qy==py){ok=0;break;}}
      if(!ok) break;
      used[i]=px*64+py;
    }
    if(!ok) continue;
    for(int i=0;i<PS;i++) g[used[i]/64][used[i]%64]=1;
    if(dfs()) return 1;
    for(int i=0;i<PS;i++) g[used[i]/64][used[i]%64]=0;
  }
  return 0;
}
int main(){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}}; genshapes(P,7);
  nodeLimit=4000000;
  int sizes[][2]={{7,7},{7,14},{14,14},{7,21},{14,21},{21,21},{7,28},{14,28},{21,28},{28,28},{7,35},{14,35},{21,35},{35,35},{9,7},{11,7},{13,7},{11,14},{13,14},{15,14},{17,14},{11,21},{13,21},{15,21}};
  for(int i=0;i<(int)(sizeof(sizes)/sizeof(sizes[0]));i++){
    N=sizes[i][0];M=sizes[i][1];
    if((N*M)%7) continue;
    memset(g,0,sizeof(g)); nodes=0;
    int r=dfs();
    printf("torus %dx%d -> %d nodes %lld\n",N,M,r,nodes); fflush(stdout);
  }
  return 0;
}
