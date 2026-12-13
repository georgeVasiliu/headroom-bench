#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int W,H;
int occ[4000];
int S[8][7][2]; int nsh=0;
int piece[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
void norm(int c[7][2],int o[7][2]){int mx=99,my=99,i;for(i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}for(i=0;i<7;i++){o[i][0]=c[i][0]-mx;o[i][1]=c[i][1]-my;}}
void addshape(int c[7][2]){int o[7][2];norm(c,o);int a[7],i,j;for(i=0;i<7;i++)a[i]=o[i][0]*100+o[i][1];
 for(i=0;i<7;i++)for(j=i+1;j<7;j++)if(a[j]<a[i]){int t=a[i];a[i]=a[j];a[j]=t;}
 for(i=0;i<nsh;i++){int b[7];for(j=0;j<7;j++)b[j]=S[i][j][0]*100+S[i][j][1];int eq=1;for(j=0;j<7;j++)if(a[j]!=b[j])eq=0;if(eq)return;}
 for(i=0;i<7;i++){S[nsh][i][0]=a[i]/100;S[nsh][i][1]=a[i]%100;}nsh++;}
int solc[400][3]; int nsol=0;
int solve(){
 int p=-1; for(int i=0;i<W*H;i++) if(!occ[i]){p=i;break;}
 if(p<0) return 1;
 int x=p%W,y=p/W;
 for(int s=0;s<nsh;s++){
  int ok=1,cells[7];
  for(int i=0;i<7;i++){int nx=(x+S[s][i][0])%W,ny=(y+S[s][i][1])%H;int q=ny*W+nx;if(occ[q]){ok=0;break;}cells[i]=q;}
  if(!ok)continue;
  // ensure distinct cells
  int dup=0;for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(cells[i]==cells[j])dup=1;
  if(dup)continue;
  for(int i=0;i<7;i++)occ[cells[i]]=1;
  solc[nsol][0]=s;solc[nsol][1]=x;solc[nsol][2]=y;nsol++;
  if(solve())return 1;
  nsol--;for(int i=0;i<7;i++)occ[cells[i]]=0;
 }
 return 0;
}
int main(int argc,char**argv){
 W=atoi(argv[1]);H=atoi(argv[2]);
 int c[7][2];for(int i=0;i<7;i++){c[i][0]=piece[i][0];c[i][1]=piece[i][1];}
 for(int r=0;r<4;r++){for(int i=0;i<7;i++){int t=c[i][0];c[i][0]=c[i][1];c[i][1]=-t;}addshape(c);int m[7][2];for(int i=0;i<7;i++){m[i][0]=-c[i][0];m[i][1]=c[i][1];}addshape(m);}
 if((W*H)%7){printf("AREA\n");return 0;}
 if(!solve()){printf("FAIL\n");return 0;}
 printf("TILED %d\n",nsol);
 int g[80][80];memset(g,0,sizeof g);
 for(int i=0;i<nsol;i++){int s=solc[i][0],X=solc[i][1],Y=solc[i][2];for(int j=0;j<7;j++)g[(Y+S[s][j][1]+H)%H][(X+S[s][j][0]+W)%W]=i+1;}
 for(int yy=0;yy<H;yy++){for(int xx=0;xx<W;xx++)printf("%2d ",g[yy][xx]);printf("\n");}
 return 0;
}
