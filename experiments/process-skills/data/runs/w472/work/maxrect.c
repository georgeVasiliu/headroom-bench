#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int shapes[8][7][2]; static int nsh;
static void norm7(int c[7][2]){int mx=999,my=999;
  for(int i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
  for(int i=0;i<7;i++){c[i][0]-=mx;c[i][1]-=my;}
  for(int a=0;a<7;a++)for(int b=a+1;b<7;b++) if(c[b][0]<c[a][0]||(c[b][0]==c[a][0]&&c[b][1]<c[a][1])){int t0=c[a][0],t1=c[a][1];c[a][0]=c[b][0];c[a][1]=c[b][1];c[b][0]=t0;c[b][1]=t1;}}
static void build(void){int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};int cur[7][2],tmp[7][2];nsh=0;
  for(int r=0;r<4;r++){for(int i=0;i<7;i++){cur[i][0]=base[i][0];cur[i][1]=base[i][1];}
    for(int k=0;k<r;k++)for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];cur[i][0]=y;cur[i][1]=-x;}
    for(int f=0;f<2;f++){for(int i=0;i<7;i++){tmp[i][0]=f?-cur[i][0]:cur[i][0];tmp[i][1]=cur[i][1];}
      norm7(tmp);int dup=0;
      for(int s=0;s<nsh;s++){int same=1;for(int i=0;i<7;i++) if(shapes[s][i][0]!=tmp[i][0]||shapes[s][i][1]!=tmp[i][1]){same=0;break;} if(same){dup=1;break;}}
      if(!dup){for(int i=0;i<7;i++){shapes[nsh][i][0]=tmp[i][0];shapes[nsh][i][1]=tmp[i][1];}nsh++;}}}}
static int W,H;
static int pl[20000][7]; static int npl;
static int bycell[900][200]; static int byn[900];
static int occ[900]; /* -1 free, >=0 covered, 2 dead */
static int chosen[200][7]; static int nchosen, bestk;
static int bestsol[200][7];
static long long nodes,nodelim; static int freen;
static void dfs(void){
  if(++nodes>nodelim)return;
  if(nchosen>bestk){bestk=nchosen;for(int i=0;i<nchosen;i++)for(int j=0;j<7;j++)bestsol[i][j]=chosen[i][j];}
  if(nchosen+freen/7<=bestk)return;
  int bestc=-1,bestn=1<<30;
  for(int c=0;c<W*H;c++) if(occ[c]<0){
    int cnt=0;
    for(int k=0;k<byn[c];k++){int p=bycell[c][k];int ok=1;for(int i=0;i<7;i++) if(occ[pl[p][i]]!= -1){ok=0;break;} if(ok)cnt++;}
    if(cnt<bestn){bestn=cnt;bestc=c;if(cnt==0)break;}}
  if(bestc<0)return;
  for(int k=0;k<byn[bestc];k++){
    int p=bycell[bestc][k];int ok=1;
    for(int i=0;i<7;i++) if(occ[pl[p][i]]!=-1){ok=0;break;}
    if(!ok)continue;
    for(int i=0;i<7;i++)occ[pl[p][i]]=1;
    freen-=7; for(int i=0;i<7;i++)chosen[nchosen][i]=pl[p][i]; nchosen++;
    dfs();
    nchosen--; freen+=7; for(int i=0;i<7;i++)occ[pl[p][i]]=-1;
  }
  /* hole branch */
  occ[bestc]=2; freen--;
  dfs();
  occ[bestc]=-1; freen++;
}
int main(int argc,char**argv){
  build();
  int w1=atoi(argv[1]),h1=atoi(argv[2]),w2=atoi(argv[3]),h2=atoi(argv[4]);
  nodelim=atoll(argv[5]);
  for(W=w1;W<=w2;W++)for(H=h1;H<=h2;H++){
    if(W*H<7)continue;
    npl=0;
    for(int s=0;s<nsh;s++){int w=0,h=0;
      for(int i=0;i<7;i++){if(shapes[s][i][0]>w)w=shapes[s][i][0];if(shapes[s][i][1]>h)h=shapes[s][i][1];}
      for(int dx=0;dx+w<W;dx++)for(int dy=0;dy+h<H;dy++){
        for(int i=0;i<7;i++) pl[npl][i]=(dy+shapes[s][i][1])*W+(dx+shapes[s][i][0]);
        npl++;}}
    for(int i=0;i<W*H;i++){byn[i]=0;occ[i]=-1;}
    for(int p=0;p<npl;p++)for(int i=0;i<7;i++){int c=pl[p][i];bycell[c][byn[c]++]=p;}
    nodes=0;nchosen=0;bestk=0;freen=W*H;
    dfs();
    printf("%dx%d cells=%d best=%d (cells %d, holes %d) nodes=%lld%s\n",W,H,W*H,bestk,bestk*7,W*H-bestk*7,nodes,nodes>nodelim?" LIMIT":"");
    fflush(stdout);
  }
  return 0;
}
