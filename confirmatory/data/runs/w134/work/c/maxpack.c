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
int W,H,N;
int st[400]; // 0 free 1 covered 2 blocked
int np=0, pl[20000][7];
int cellpl[400][200], cellpln[400];
int best;
long long nodes;
int bestsol[200]; int cursol[200], ncur;
int sol[200][7];
int timelimit_hit;
void dfs(int pieces){
  nodes++;
  if(nodes%20000000LL==0){}
  int first=-1, freecnt=0;
  for(int i=0;i<N;i++) if(st[i]==0){ if(first<0)first=i; freecnt++; }
  if(pieces + freecnt/7 <= best) return;
  if(first<0){ if(pieces>best){best=pieces; for(int i=0;i<ncur;i++) memcpy(sol[i],pl[cursol[i]],sizeof(sol[i])); } return; }
  // try placements covering first
  for(int t=0;t<cellpln[first];t++){
    int p=cellpl[first][t]; int ok=1;
    for(int i=0;i<7;i++) if(st[pl[p][i]]){ok=0;break;}
    if(!ok) continue;
    for(int i=0;i<7;i++) st[pl[p][i]]=1;
    cursol[ncur++]=p;
    dfs(pieces+1);
    ncur--;
    for(int i=0;i<7;i++) st[pl[p][i]]=0;
  }
  // block first
  st[first]=2;
  dfs(pieces);
  st[first]=0;
}
int main(int argc,char**argv){
  gen();
  int sizes[][2]={{4,4},{5,5},{6,6},{7,7},{8,8},{9,9},{10,10},{11,11},{12,12},{14,14},{7,14},{6,7},{7,10},{8,11},{10,14},{13,13},{15,15},{16,16}};
  int ns=sizeof(sizes)/sizeof(sizes[0]);
  for(int k=0;k<ns;k++){
    W=sizes[k][0];H=sizes[k][1];N=W*H;
    np=0;
    for(int s=0;s<nsh;s++){
      int mw=0,mh=0;
      for(int i=0;i<7;i++){if(shp[s][i][0]>mw)mw=shp[s][i][0];if(shp[s][i][1]>mh)mh=shp[s][i][1];}
      for(int dx=0;dx+mw<W;dx++)for(int dy=0;dy+mh<H;dy++){
        for(int i=0;i<7;i++){pl[np][i]=(shp[s][i][1]+dy)*W+(shp[s][i][0]+dx);}
        np++;
      }
    }
    for(int i=0;i<N;i++)cellpln[i]=0;
    for(int p=0;p<np;p++)for(int i=0;i<7;i++)cellpl[pl[p][i]][cellpln[pl[p][i]]++]=p;
    memset(st,0,sizeof(int)*N);
    best=0;ncur=0;nodes=0;
    dfs(0);
    printf("%dx%d: best=%d (area bound %d) nodes=%lld\n",W,H,best,N/7,nodes);
    fflush(stdout);
  }
  return 0;
}
