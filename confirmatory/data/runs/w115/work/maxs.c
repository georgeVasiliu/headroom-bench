#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static int W,H,N;
static int pl[20000][7]; static int np=0;
static int *cellStart,*cellCnt;
static unsigned char occ[600];
static int freeC,best,pieces;
static int sol[100][7],bsol[100][7];
static int st[600],vis[600],stamp=0;
static long long nodes=0; static double tlimit=0; static clock_t t0;
static int islOK(){
  int need=0; stamp++;
  for(int s=0;s<N;s++){
    if(occ[s]||vis[s]==stamp)continue;
    int sp=0;st[s]=s;vis[s]=stamp;st[sp++]=s;int sz=0;
    while(sp){int c=st[--sp];sz++;int x=c%W,y=c/W;
      if(x>0){int n=c-1;if(!occ[n]&&vis[n]!=stamp){vis[n]=stamp;st[sp++]=n;}}
      if(x<W-1){int n=c+1;if(!occ[n]&&vis[n]!=stamp){vis[n]=stamp;st[sp++]=n;}}
      if(y>0){int n=c-W;if(!occ[n]&&vis[n]!=stamp){vis[n]=stamp;st[sp++]=n;}}
      if(y<H-1){int n=c+W;if(!occ[n]&&vis[n]!=stamp){vis[n]=stamp;st[sp++]=n;}}
    }
    need+=sz%7;
  }
  return need<=freeC-7*best+ (0); /* crude */
}
static int rec(int i){
  nodes++;
  if((nodes&0xFFFF)==0 && tlimit>0 && (double)(clock()-t0)/CLOCKS_PER_SEC>tlimit) return -1;
  while(i<N&&occ[i])i++;
  if(pieces+freeC/7<=best) return 0;
  if(i>=N){ if(pieces>best){best=pieces;for(int k=0;k<best;k++)for(int t=0;t<7;t++)bsol[k][t]=sol[k][t];} return 0;}
  int s=cellStart[i],e=s+cellCnt[i];
  for(int k=s;k<e;k++){int*c=pl[k];
    if(occ[c[0]]||occ[c[1]]||occ[c[2]]||occ[c[3]]||occ[c[4]]||occ[c[5]]||occ[c[6]])continue;
    for(int t=0;t<7;t++)occ[c[t]]=1; freeC-=7; pieces++;
    for(int t=0;t<7;t++)sol[pieces-1][t]=c[t];
    int r=rec(i+1); if(r<0)return -1;
    pieces--;freeC+=7;for(int t=0;t<7;t++)occ[c[t]]=0;
  }
  occ[i]=1;freeC--; int r=rec(i+1); freeC++;occ[i]=0; if(r<0)return -1;
  return 0;
}
int main(int argc,char**argv){
  W=atoi(argv[1]);H=atoi(argv[2]);tlimit=atof(argv[3]);
  N=W*H; t0=clock();
  cellStart=malloc(4*(N+1));cellCnt=calloc(N+1,4);
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int shapes[8][7][2];int ns=0;int cur[7][2];
  for(int t=0;t<7;t++){cur[t][0]=base[t][0];cur[t][1]=base[t][1];}
  for(int r=0;r<4;r++){int nx[7][2];
    for(int t=0;t<7;t++){nx[t][0]=cur[t][1];nx[t][1]=-cur[t][0];}
    for(int t=0;t<7;t++){cur[t][0]=nx[t][0];cur[t][1]=nx[t][1];}
    for(int f=0;f<2;f++){int s[7][2];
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
    for(int t=0;t<7;t++){int x=ox+shapes[si][t][0],y=oy+shapes[si][t][1];if(x<0||x>=W||y<0||y>=H){ok=0;break;}idx[t]=y*W+x;}
    if(!ok)continue;
    int mn=idx[0];for(int t=1;t<7;t++)if(idx[t]<mn)mn=idx[t];
    for(int t=0;t<7;t++)pl[np][t]=idx[t];
    for(int t=0;t<7;t++)if(pl[np][t]==mn){int tmp=pl[np][0];pl[np][0]=mn;pl[np][t]=tmp;break;}
    cellCnt[mn]++;np++;
  }
  int acc=0;for(int i=0;i<N;i++){cellStart[i]=acc;acc+=cellCnt[i];}
  int*fill=malloc(4*N);for(int i=0;i<N;i++)fill[i]=cellStart[i];
  static int pl2[20000][7];
  for(int p=0;p<np;p++){int a=pl[p][0];int q=fill[a]++;for(int t=0;t<7;t++)pl2[q][t]=pl[p][t];}
  memcpy(pl,pl2,sizeof(int)*7*np);
  freeC=N;best=0;
  int r=rec(0);
  printf("%dx%d best=%d waste=%d %s nodes=%lld t=%.1f\n",W,H,best,N-7*best,(r<0?"TIMEOUT":"PROVEN"),nodes,(double)(clock()-t0)/CLOCKS_PER_SEC);
  return 0;
}
