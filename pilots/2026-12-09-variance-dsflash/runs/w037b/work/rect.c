#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
int W,H;
int occ[64][64];
int ori[8][7][2]; int nori=0;
int best[400][7][2]; int nsol=0; int maxsol=1;
// placements per cell
int (*pl)[7][2]; int plcell[4096]; int npl=0;
int listhead[64*64], *listnext;
long long nodes=0;
int found=0;
void genori(){
 int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
 int seen[8][7][2]; int ns=0;
 for(int r=0;r<4;r++){
  for(int f=0;f<2;f++){
   int t[7][2];
   for(int i=0;i<7;i++){int x=base[i][0],y=base[i][1];
     for(int k=0;k<r;k++){int nx=y,ny=-x;x=nx;y=ny;}
     if(f)x=-x;
     t[i][0]=x;t[i][1]=y;}
   int mx=100,my=100;for(int i=0;i<7;i++){if(t[i][0]<mx)mx=t[i][0];if(t[i][1]<my)my=t[i][1];}
   for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
   // sort
   for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}}
   int dup=0;for(int s=0;s<ns;s++){int eq=1;for(int i=0;i<7;i++)if(seen[s][i][0]!=t[i][0]||seen[s][i][1]!=t[i][1])eq=0;if(eq)dup=1;}
   if(!dup){for(int i=0;i<7;i++){seen[ns][i][0]=t[i][0];seen[ns][i][1]=t[i][1];}ns++;}
  }
 }
 nori=ns;
 for(int s=0;s<ns;s++)for(int i=0;i<7;i++){ori[s][i][0]=seen[s][i][0];ori[s][i][1]=seen[s][i][1];}
}
int firstempty(){
 for(int y=0;y<H;y++)for(int x=0;x<W;x++)if(!occ[y][x])return y*W+x;
 return -1;
}
int cur[400][7][2];int depth=0;
void dfs(){
 nodes++;
 int c=firstempty();
 if(c<0){found++;nsol++;
   if(nsol<=maxsol){for(int i=0;i<depth;i++)for(int j=0;j<7;j++){best[i][j][0]=cur[i][j][0];best[i][j][1]=cur[i][j][1];}}
   return;}
 int y=c/W,x=c%W;
 for(int p=listhead[c];p>=0;p=listnext[p]){
   int ok=1;
   for(int i=0;i<7;i++){int cx=pl[p][i][0],cy=pl[p][i][1];if(cx<0||cy<0||cx>=W||cy>=H||occ[cy][cx]){ok=0;break;}}
   if(!ok)continue;
   for(int i=0;i<7;i++)occ[pl[p][i][1]][pl[p][i][0]]=1;
   for(int i=0;i<7;i++){cur[depth][i][0]=pl[p][i][0];cur[depth][i][1]=pl[p][i][1];}
   depth++;
   dfs();
   depth--;
   for(int i=0;i<7;i++)occ[pl[p][i][1]][pl[p][i][0]]=0;
   if(nsol>maxsol)return;
 }
}
int main(int argc,char**argv){
 W=atoi(argv[1]);H=atoi(argv[2]);if(argc>3)maxsol=atoi(argv[3]);
 genori();
 printf("orientations %d\n",nori);
 if((W*H)%7){printf("area not mult of 7\n");}
 // generate placements
 pl=malloc(sizeof(*pl)*8*W*H);
 listnext=malloc(sizeof(int)*8*W*H);
 for(int i=0;i<W*H;i++)listhead[i]=-1;
 for(int s=0;s<nori;s++)for(int dy=-(H);dy<=H;dy++)for(int dx=-4;dx<=W;dx++){
   int cells[7][2];int ok=1;
   for(int i=0;i<7;i++){cells[i][0]=ori[s][i][0]+dx;cells[i][1]=ori[s][i][1]+dy;if(cells[i][0]<0||cells[i][1]<0||cells[i][0]>=W||cells[i][1]>=H){ok=0;break;}}
   if(!ok)continue;
   for(int i=0;i<7;i++){pl[npl][i][0]=cells[i][0];pl[npl][i][1]=cells[i][1];}
   for(int i=0;i<7;i++){int cc=cells[i][1]*W+cells[i][0];listnext[npl]=listhead[cc];listhead[cc]=npl;}
   npl++;
 }
 printf("placements %d\n",npl);
 dfs();
 printf("solutions found (capped): %d nodes %lld\n",nsol,nodes);
 if(nsol>0){
  for(int i=0;i<W*H/7;i++){printf("piece %d:",i);for(int j=0;j<7;j++)printf(" (%d,%d)",best[i][j][0],best[i][j][1]);printf("\n");}
 }
 return 0;
}
