#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int W,H,N;
static int pl[40000][7]; static int np=0;
static int *cellStart,*cellCnt;
static unsigned char occ[1000];
static int pieces,T;
static long long nodes=0,nodeLimit;
static int found=0;
static int solc[200][7];
static int rec(int i){
  nodes++; if(nodes>nodeLimit) return 0;
  while(i<N&&occ[i])i++;
  if(pieces==T){found=1;return 1;}
  if(i>=N) return 0;
  int s=cellStart[i],e=s+cellCnt[i];
  for(int k=s;k<e;k++){ int *c=pl[k]; int ok=1;
    for(int t=0;t<7;t++) if(occ[c[t]]){ok=0;break;}
    if(!ok)continue;
    for(int t=0;t<7;t++)occ[c[t]]=1; pieces++;
    for(int t=0;t<7;t++) solc[pieces-1][t]=c[t];
    if(rec(i+1))return 1;
    pieces--; for(int t=0;t<7;t++)occ[c[t]]=0;
  }
  return 0;
}
int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]);nodeLimit=atoll(argv[3]);
  N=W*H; T=N/7;
  cellStart=malloc(4*(N+1));cellCnt=calloc(N+1,4);
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int shapes[8][7][2];int ns=0;int cur[7][2];
  for(int t=0;t<7;t++){cur[t][0]=base[t][0];cur[t][1]=base[t][1];}
  for(int r=0;r<4;r++){
    int nx[7][2];
    for(int t=0;t<7;t++){nx[t][0]=cur[t][1];nx[t][1]=-cur[t][0];}
    for(int t=0;t<7;t++){cur[t][0]=nx[t][0];cur[t][1]=nx[t][1];}
    for(int f=0;f<2;f++){
      int s[7][2];
      for(int t=0;t<7;t++){s[t][0]=f?-cur[t][0]:cur[t][0];s[t][1]=cur[t][1];}
      int mx=0,my=0;for(int t=0;t<7;t++){if(s[t][0]<mx)mx=s[t][0];if(s[t][1]<my)my=s[t][1];}
      for(int t=0;t<7;t++){s[t][0]-=mx;s[t][1]-=my;}
      int dup=0;
      for(int u=0;u<ns&&!dup;u++){int used[7]={0};int ok=1;
        for(int t=0;t<7;t++){int f2=0;for(int v=0;v<7;v++)if(!used[v]&&shapes[u][v][0]==s[t][0]&&shapes[u][v][1]==s[t][1]){used[v]=1;f2=1;break;}if(!f2){ok=0;break;}}
        if(ok)dup=1;}
      if(!dup){for(int t=0;t<7;t++){shapes[ns][t][0]=s[t][0];shapes[ns][t][1]=s[t][1];}ns++;}
    }
  }
  for(int si=0;si<ns;si++)for(int oy=0;oy<H;oy++)for(int ox=0;ox<W;ox++){
    int idx[7];int ok=1;
    for(int t=0;t<7;t++){int x=(ox+shapes[si][t][0])%W,y=(oy+shapes[si][t][1])%H;idx[t]=y*W+x;}
    int seen[7];for(int t=0;t<7;t++)seen[t]=idx[t];
    for(int a=0;a<7;a++)for(int b=a+1;b<7;b++)if(seen[a]==seen[b])ok=0;
    if(!ok)continue;
    int mn=idx[0];for(int t=1;t<7;t++)if(idx[t]<mn)mn=idx[t];
    for(int t=0;t<7;t++)pl[np][t]=idx[t];
    for(int t=0;t<7;t++)if(pl[np][t]==mn){int tmp=pl[np][0];pl[np][0]=mn;pl[np][t]=tmp;break;}
    cellCnt[mn]++;np++;
  }
  int acc=0;for(int i=0;i<N;i++){cellStart[i]=acc;acc+=cellCnt[i];}
  int *fill=malloc(4*N);for(int i=0;i<N;i++)fill[i]=cellStart[i];
  static int pl2[40000][7];
  for(int p=0;p<np;p++){int a=pl[p][0];int q=fill[a]++;for(int t=0;t<7;t++)pl2[q][t]=pl[p][t];}
  memcpy(pl,pl2,sizeof(int)*7*np);
  int r=rec(0);
  printf("%dx%d %s nodes=%lld\n",W,H,(r&&found)?"TILED":"no",nodes);
  if(r&&found){for(int k=0;k<pieces;k++){for(int t=0;t<7;t++)printf("%d %d ",solc[k][t]%W,solc[k][t]/W);printf("\n");}}
  return 0;
}
