#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int P,Q;
int occ[64][64];
int ori[8][7][2]; int nori;
int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int (*pl)[7][2]; int listhead[4096],*listnext; int npl=0;
long long nodes=0,limit=0; int nsol=0,maxsol=1;
void genori(){
 int seen[8][7][2]; int ns=0;
 for(int r=0;r<4;r++)for(int f=0;f<2;f++){
  int t[7][2];
  for(int i=0;i<7;i++){int x=base[i][0],y=base[i][1];
   for(int k=0;k<r;k++){int nx=y,ny=-x;x=nx;y=ny;}
   if(f)x=-x; t[i][0]=x;t[i][1]=y;}
  int mx=100,my=100;for(int i=0;i<7;i++){if(t[i][0]<mx)mx=t[i][0];if(t[i][1]<my)my=t[i][1];}
  for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
  for(int i=0;i<7;i++)for(int j=i+1;j<7;j++){if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}}
  int dup=0;for(int s=0;s<ns;s++){int eq=1;for(int i=0;i<7;i++)if(seen[s][i][0]!=t[i][0]||seen[s][i][1]!=t[i][1])eq=0;if(eq)dup=1;}
  if(!dup){for(int i=0;i<7;i++){seen[ns][i][0]=t[i][0];seen[ns][i][1]=t[i][1];}ns++;}
 }
 nori=ns; for(int s=0;s<ns;s++)for(int i=0;i<7;i++){ori[s][i][0]=seen[s][i][0];ori[s][i][1]=seen[s][i][1];}
}
int sol[400][7][2];
void dfs(int depth){
 nodes++; if(nodes>limit) return;
 int c=-1; for(int y=0;y<Q&&c<0;y++)for(int x=0;x<P;x++)if(!occ[y][x]){c=y*P+x;break;}
 if(c<0){nsol++; if(nsol==1){for(int i=0;i<depth;i++)for(int j=0;j<7;j++){sol[i][j][0]=pl[0][0][0];} }
   return;}
 for(int p=listhead[c];p>=0;p=listnext[p]){
  int ok=1; for(int i=0;i<7;i++){int cx=pl[p][i][0],cy=pl[p][i][1]; if(occ[cy][cx]){ok=0;break;}}
  if(!ok)continue;
  for(int i=0;i<7;i++)occ[pl[p][i][1]][pl[p][i][0]]=1;
  dfs(depth+1);
  for(int i=0;i<7;i++)occ[pl[p][i][1]][pl[p][i][0]]=0;
  if(nsol>maxsol)return;
 }
}
int main(int argc,char**argv){
 P=atoi(argv[1]);Q=atoi(argv[2]); if(argc>3)limit=atoll(argv[3]); else limit=5000000;
 genori();
 if((P*Q)%7){printf("%dx%d torus: area not div 7\n",P,Q);return 0;}
 pl=malloc(sizeof(*pl)*8*P*Q); listnext=malloc(sizeof(int)*8*P*Q);
 for(int i=0;i<P*Q;i++)listhead[i]=-1;
 for(int s=0;s<nori;s++)for(int dy=0;dy<Q;dy++)for(int dx=0;dx<P;dx++){
   int cells[7][2];
   for(int i=0;i<7;i++){cells[i][0]=((ori[s][i][0]+dx)%P+P)%P;cells[i][1]=((ori[s][i][1]+dy)%Q+Q)%Q;}
   int dup=0;for(int i=0;i<7&&!dup;i++)for(int j=i+1;j<7;j++)if(cells[i][0]==cells[j][0]&&cells[i][1]==cells[j][1]){dup=1;break;}
   if(dup)continue;
   for(int i=0;i<7;i++){pl[npl][i][0]=cells[i][0];pl[npl][i][1]=cells[i][1];}
   for(int i=0;i<7;i++){int cc=cells[i][1]*P+cells[i][0];listnext[npl]=listhead[cc];listhead[cc]=npl;}
   npl++;
 }
 memset(occ,0,sizeof(occ)); nodes=0; nsol=0;
 dfs(0);
 printf("%dx%d torus: sols=%d nodes=%lld npl=%d\n",P,Q,nsol,nodes,npl);
 return 0;
}
