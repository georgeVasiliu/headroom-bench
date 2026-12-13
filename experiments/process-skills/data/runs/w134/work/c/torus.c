#include <stdio.h>
#include <string.h>
#include <stdlib.h>
int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int nsh=0, shp[8][7][2];
void addshape(int c[7][2]){
  int mx=99,my=99;
  for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
  int t[7][2];
  for(int i=0;i<7;i++){t[i][0]=c[i][0]-mx;t[i][1]=c[i][1]-my;}
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0];t[i][0]=t[j][0];t[j][0]=a;a=t[i][1];t[i][1]=t[j][1];t[j][1]=a;}
  for(int s=0;s<nsh;s++){int same=1;for(int i=0;i<7;i++)if(shp[s][i][0]!=t[i][0]||shp[s][i][1]!=t[i][1])same=0;if(same)return;}
  for(int i=0;i<7;i++){shp[nsh][i][0]=t[i][0];shp[nsh][i][1]=t[i][1];}
  nsh++;
}
void gen(){int cur[7][2];for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}
 for(int r=0;r<4;r++){int nx[7][2];for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];}
  for(int i=0;i<7;i++){cur[i][0]=nx[i][0];cur[i][1]=nx[i][1];}
  addshape(cur);int m[7][2];for(int i=0;i<7;i++){m[i][0]=-cur[i][0];m[i][1]=cur[i][1];}addshape(m);}}
int W,H,N,st[400];
int np=0,pl[8000][7],cellpl[400][400],cellpln[400];
long long nodes,limit;
int dfs(){
  nodes++; if(nodes>limit) return -1;
  int f=-1;
  for(int i=0;i<N;i++) if(!st[i]){f=i;break;}
  if(f<0) return 1;
  for(int t=0;t<cellpln[f];t++){
    int p=cellpl[f][t];int ok=1;
    for(int i=0;i<7;i++) if(st[pl[p][i]]){ok=0;break;}
    if(!ok)continue;
    for(int i=0;i<7;i++)st[pl[p][i]]=1;
    int r=dfs();
    if(r!=0) return r;
    for(int i=0;i<7;i++)st[pl[p][i]]=0;
  }
  return 0;
}
int main(){
  gen(); limit=20000000LL;
  for(int a=1;a<=20;a++)for(int b=a;b<=20;b++){
    if((a*b)%7)continue;
    W=a;H=b;N=W*H;
    np=0;
    for(int s=0;s<nsh;s++){
      int mw=0,mh=0;
      for(int i=0;i<7;i++){if(shp[s][i][0]>mw)mw=shp[s][i][0];if(shp[s][i][1]>mh)mh=shp[s][i][1];}
      if(mw>=W&&mw>0) {} // allow wrap
      for(int dx=0;dx<W;dx++)for(int dy=0;dy<H;dy++){
        // build cell set with wrap; must be 7 distinct cells
        int used[7];int okc=1;
        for(int i=0;i<7;i++){
          int x=(shp[s][i][0]+dx)%W, y=(shp[s][i][1]+dy)%H;
          used[i]=y*W+x;
        }
        for(int i=0;i<7&&okc;i++)for(int j=i+1;j<7;j++) if(used[i]==used[j]){okc=0;break;}
        if(!okc)continue;
        memcpy(pl[np],used,sizeof(used));
        np++;
      }
    }
    for(int i=0;i<N;i++)cellpln[i]=0;
    for(int p=0;p<np;p++)for(int i=0;i<7;i++)cellpl[pl[p][i]][cellpln[pl[p][i]]++]=p;
    memset(st,0,sizeof(int)*N);
    nodes=0;
    int r=dfs();
    printf("torus %dx%d: %s nodes=%lld\n",a,b,r==1?"TILES":(r==0?"NO":"LIMIT"),nodes);
    fflush(stdout);
  }
  return 0;
}
