#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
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
static int W,H,ncells;
static int pl[20000][7]; static int npl;
static int bycell[3000][250]; static int byn[3000];
static int occ[3000]; static int sol[600]; static int nsol; static int found;
static long long nodes,nodelim;
static void dfs(void){
  if(found)return;
  if(++nodes>nodelim)return;
  int bestc=-1,bestn=1<<30;
  for(int c=0;c<ncells;c++) if(occ[c]<0){
    int cnt=0;
    for(int k=0;k<byn[c];k++){int p=bycell[c][k];int ok=1;for(int i=0;i<7;i++) if(occ[pl[p][i]]>=0){ok=0;break;} if(ok)cnt++;}
    if(cnt<bestn){bestn=cnt;bestc=c;if(cnt==0)break;}}
  if(bestc<0){found=1;return;}
  if(bestn==0)return;
  for(int k=0;k<byn[bestc];k++){
    int p=bycell[bestc][k];int ok=1;
    for(int i=0;i<7;i++) if(occ[pl[p][i]]>=0){ok=0;break;}
    if(!ok)continue;
    for(int i=0;i<7;i++)occ[pl[p][i]]=1; sol[nsol++]=p;
    dfs();
    if(found)return;
    nsol--; for(int i=0;i<7;i++)occ[pl[p][i]]=-1;
  }
}
int main(int argc,char**argv){
  build(); W=atoi(argv[1]);H=atoi(argv[2]); nodelim=atoll(argv[3]);
  ncells=W*H;
  if(ncells%7){printf("%dx%d area not div7\n",W,H);return 0;}
  npl=0;
  for(int s=0;s<nsh;s++){int w=0,h=0;
    for(int i=0;i<7;i++){if(shapes[s][i][0]>w)w=shapes[s][i][0];if(shapes[s][i][1]>h)h=shapes[s][i][1];}
    for(int dx=0;dx+w<W;dx++)for(int dy=0;dy+h<H;dy++){
      for(int i=0;i<7;i++) pl[npl][i]=(dy+shapes[s][i][1])*W+(dx+shapes[s][i][0]);
      npl++;}}
  for(int i=0;i<ncells;i++){byn[i]=0;occ[i]=-1;}
  for(int p=0;p<npl;p++)for(int i=0;i<7;i++){int c=pl[p][i];bycell[c][byn[c]++]=p;}
  nodes=0;nsol=0;found=0;
  dfs();
  printf("%dx%d npl=%d %s nodes=%lld\n",W,H,npl,found?"TILED":"NO",nodes);
  if(found){FILE*f=fopen("/work/exact_out.txt","w");for(int k=0;k<nsol;k++){int p=sol[k];for(int i=0;i<7;i++)fprintf(f,"%d %d ",pl[p][i]%W,pl[p][i]/W);fprintf(f,"\n");}fclose(f);}
  return 0;
}
