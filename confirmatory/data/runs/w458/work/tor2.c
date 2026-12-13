#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <time.h>
int N,M; int g[64][64];
int shapes[8][7][2]; int nsh;
long long nodes, nodeLimit;
int sol[200][7][2]; int nsol;
double t0;
double now(){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+1e-9*t.tv_nsec;}
int dfs(){
  int cx=-1,cy=-1;
  for(int y=0;y<M&&cx<0;y++)for(int x=0;x<N;x++) if(!g[x][y]){cx=x;cy=y;break;}
  if(cx<0) return 1;
  if(++nodes>nodeLimit) return 0;
  if((nodes&4095)==0&&now()-t0>3.0) return 0;
  for(int s=0;s<nsh;s++)for(int k=0;k<7;k++){
    int ox=cx-shapes[s][k][0], oy=cy-shapes[s][k][1];
    int px[7],py[7]; int ok=1;
    for(int i=0;i<7;i++){
      int a=((ox+shapes[s][i][0])%N+N)%N, b=((oy+shapes[s][i][1])%M+M)%M;
      if(g[a][b]){ok=0;break;}
      for(int j=0;j<i;j++) if(px[j]==a&&py[j]==b){ok=0;break;}
      if(!ok) break;
      px[i]=a;py[i]=b;
    }
    if(!ok) continue;
    for(int i=0;i<7;i++){g[px[i]][py[i]]=1;sol[nsol][i][0]=px[i];sol[nsol][i][1]=py[i];}
    nsol++;
    if(dfs()) return 1;
    nsol--;
    for(int i=0;i<7;i++) g[px[i]][py[i]]=0;
  }
  return 0;
}
int main(int argc,char**argv){
  int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int cur[7][2]; memcpy(cur,P,sizeof(P)); nsh=0;
  for(int r=0;r<4;r++){
    for(int f=0;f<2;f++){
      int t[7][2];
      for(int i=0;i<7;i++){t[i][0]=f?-cur[i][0]:cur[i][0];t[i][1]=cur[i][1];}
      int mx=99,my=99;for(int i=0;i<7;i++){if(t[i][0]<mx)mx=t[i][0];if(t[i][1]<my)my=t[i][1];}
      for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
      for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(t[i][0]>t[j][0]||(t[i][0]==t[j][0]&&t[i][1]>t[j][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
      int dup=0;
      for(int s=0;s<nsh;s++){int same=1;for(int i=0;i<7;i++) if(shapes[s][i][0]!=t[i][0]||shapes[s][i][1]!=t[i][1]){same=0;break;} if(same){dup=1;break;}}
      if(!dup){memcpy(shapes[nsh],t,sizeof(int)*14);nsh++;}
    }
    int t2[7][2];for(int i=0;i<7;i++){t2[i][0]=cur[i][1];t2[i][1]=-cur[i][0];}
    memcpy(cur,t2,sizeof(t2));
  }
  nodeLimit=atoll(argv[3]);
  N=atoi(argv[1]);M=atoi(argv[2]);
  memset(g,0,sizeof(g)); nsol=0; nodes=0; t0=now();
  int r=dfs();
  fprintf(stderr,"%dx%d torus -> %d nodes %lld\n",N,M,r,nodes);
  if(r){ for(int i=0;i<nsol;i++){for(int k=0;k<7;k++) printf("%d %d ",sol[i][k][0],sol[i][k][1]); printf("\n");} }
  return 0;
}
