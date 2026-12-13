// exact tiler for a region: W H then list of holes "x y" pairs
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int W,H;
char occ[2000];
int S[8][7][2]; int nsh=0;
int piece[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
void norm(int c[7][2],int o[7][2]){int mx=99,my=99,i;for(i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}for(i=0;i<7;i++){o[i][0]=c[i][0]-mx;o[i][1]=c[i][1]-my;}}
void addshape(int c[7][2]){int o[7][2];norm(c,o);int a[7],i,j;for(i=0;i<7;i++)a[i]=o[i][0]*100+o[i][1];
 for(i=0;i<7;i++)for(j=i+1;j<7;j++)if(a[j]<a[i]){int t=a[i];a[i]=a[j];a[j]=t;}
 for(i=0;i<nsh;i++){int b[7];for(j=0;j<7;j++)b[j]=S[i][j][0]*100+S[i][j][1];int eq=1;for(j=0;j<7;j++)if(a[j]!=b[j])eq=0;if(eq)return;}
 for(i=0;i<7;i++){S[nsh][i][0]=a[i]/100;S[nsh][i][1]=a[i]%100;}nsh++;}
int solc[400][3]; int nsol=0; int total;
int solve(){
 int p=-1; for(int i=0;i<W*H;i++) if(!occ[i]){p=i;break;}
 if(p<0) return 1;
 int x=p%W,y=p/W;
 for(int s=0;s<nsh;s++){
  int ok=1,cells[7];
  for(int i=0;i<7;i++){int nx=x+S[s][i][0],ny=y+S[s][i][1];if(nx>=W||ny>=H){ok=0;break;}int q=ny*W+nx;if(occ[q]){ok=0;break;}cells[i]=q;}
  if(!ok)continue;
  for(int i=0;i<7;i++)occ[cells[i]]=1;
  solc[nsol][0]=s;solc[nsol][1]=x;solc[nsol][2]=y;nsol++;
  if(solve())return 1;
  nsol--;for(int i=0;i<7;i++)occ[cells[i]]=0;
 }
 return 0;
}
int main(){
 scanf("%d %d",&W,&H);
 int x,y; total=W*H;
 while(scanf("%d %d",&x,&y)==2){occ[y*W+x]=1;total--;}
 int c[7][2];for(int i=0;i<7;i++){c[i][0]=piece[i][0];c[i][1]=piece[i][1];}
 for(int r=0;r<4;r++){for(int i=0;i<7;i++){int t=c[i][0];c[i][0]=c[i][1];c[i][1]=-t;}addshape(c);int m[7][2];for(int i=0;i<7;i++){m[i][0]=-c[i][0];m[i][1]=c[i][1];}addshape(m);}
 if(total%7){printf("NOPIECE\n");return 0;}
 if(!solve()){printf("FAIL\n");return 0;}
 printf("OK %d\n",nsol);
 int g[60][60];memset(g,0,sizeof g);
 for(int i=0;i<nsol;i++){int s=solc[i][0],X=solc[i][1],Y=solc[i][2];for(int j=0;j<7;j++)g[Y+S[s][j][1]][X+S[s][j][0]]=i+1;}
 for(int yy=0;yy<H;yy++){for(int xx=0;xx<W;xx++)printf("%2d ",g[yy][xx]);printf("\n");}
 return 0;
}
