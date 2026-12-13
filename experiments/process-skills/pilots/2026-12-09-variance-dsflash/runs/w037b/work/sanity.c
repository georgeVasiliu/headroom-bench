#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int W,H;
int occ[64][64];
int base[7][2]; int nb;
int ori[8][7][2]; int nori=0;
int (*pl)[7][2]; int listhead[4096], *listnext; int npl=0;
long long nodes=0; int nsol=0;
void genori(){
 int seen[8][7][2]; int ns=0;
 for(int r=0;r<4;r++)for(int f=0;f<2;f++){
  int t[7][2];
  for(int i=0;i<nb;i++){int x=base[i][0],y=base[i][1];
   for(int k=0;k<r;k++){int nx=y,ny=-x;x=nx;y=ny;}
   if(f)x=-x; t[i][0]=x;t[i][1]=y;}
  int mx=100,my=100;for(int i=0;i<nb;i++){if(t[i][0]<mx)mx=t[i][0];if(t[i][1]<my)my=t[i][1];}
  for(int i=0;i<nb;i++){t[i][0]-=mx;t[i][1]-=my;}
  for(int i=0;i<nb;i++)for(int j=i+1;j<nb;j++){if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}}
  int dup=0;for(int s=0;s<ns;s++){int eq=1;for(int i=0;i<nb;i++)if(seen[s][i][0]!=t[i][0]||seen[s][i][1]!=t[i][1])eq=0;if(eq)dup=1;}
  if(!dup){for(int i=0;i<nb;i++){seen[ns][i][0]=t[i][0];seen[ns][i][1]=t[i][1];}ns++;}
 }
 nori=ns; for(int s=0;s<ns;s++)for(int i=0;i<nb;i++){ori[s][i][0]=seen[s][i][0];ori[s][i][1]=seen[s][i][1];}
}
void dfs(){
 nodes++;
 int c=-1; for(int y=0;y<H&&c<0;y++)for(int x=0;x<W;x++)if(!occ[y][x]){c=y*W+x;break;}
 if(c<0){nsol++;return;}
 for(int p=listhead[c];p>=0;p=listnext[p]){
  int ok=1; for(int i=0;i<nb;i++){int cx=pl[p][i][0],cy=pl[p][i][1];if(cx<0||cy<0||cx>=W||cy>=H||occ[cy][cx]){ok=0;break;}}
  if(!ok)continue;
  for(int i=0;i<nb;i++)occ[pl[p][i][1]][pl[p][i][0]]=1;
  dfs();
  for(int i=0;i<nb;i++)occ[pl[p][i][1]][pl[p][i][0]]=0;
  if(nsol>200)return;
 }
}
int main(int argc,char**argv){
 W=atoi(argv[1]);H=atoi(argv[2]);
 // piece from argv: triples x,y,...
 int n=atoi(argv[3]); nb=n;
 for(int i=0;i<n;i++){base[i][0]=atoi(argv[4+2*i]);base[i][1]=atoi(argv[5+2*i]);}
 genori(); printf("nori %d\n",nori);
 pl=malloc(sizeof(*pl)*8*W*H*4); listnext=malloc(sizeof(int)*8*W*H*4);
 for(int i=0;i<W*H;i++)listhead[i]=-1;
 for(int s=0;s<nori;s++)for(int dy=-H;dy<=H;dy++)for(int dx=-8;dx<=W+8;dx++){
  int cells[7][2];int ok=1;
  for(int i=0;i<nb;i++){cells[i][0]=ori[s][i][0]+dx;cells[i][1]=ori[s][i][1]+dy;if(cells[i][0]<0||cells[i][1]<0||cells[i][0]>=W||cells[i][1]>=H){ok=0;break;}}
  if(!ok)continue;
  for(int i=0;i<nb;i++){pl[npl][i][0]=cells[i][0];pl[npl][i][1]=cells[i][1];}
  for(int i=0;i<nb;i++){int cc=cells[i][1]*W+cells[i][0];listnext[npl]=listhead[cc];listhead[cc]=npl;}
  npl++;
 }
 dfs(); printf("solutions %d nodes %lld\n",nsol,nodes);
 return 0;
}
