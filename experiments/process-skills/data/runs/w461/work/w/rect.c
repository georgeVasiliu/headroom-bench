#include <stdio.h>
#include <string.h>
#include <stdlib.h>
int W,H;
int occ[400];
int shapes[8][7][2]; int ns=0;
int ori[8][7][2];
int piece[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
void norm(int c[7][2],int o[7][2]){int mx=99,my=99,i;for(i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}for(i=0;i<7;i++){o[i][0]=c[i][0]-mx;o[i][1]=c[i][1]-my;}}
int seen[8][7][2];
int nsh=0;
void addshape(int c[7][2]){int o[7][2];norm(c,o);
 // canonical: sort cells
 int a[7],i,j;for(i=0;i<7;i++)a[i]=o[i][0]*100+o[i][1];
 for(i=0;i<7;i++)for(j=i+1;j<7;j++)if(a[j]<a[i]){int t=a[i];a[i]=a[j];a[j]=t;}
 for(i=0;i<nsh;i++){int b[7];for(j=0;j<7;j++)b[j]=seen[i][j][0]*100+seen[i][j][1];
   int eq=1;for(j=0;j<7;j++)if(a[j]!=b[j])eq=0; if(eq)return;}
 for(i=0;i<7;i++){seen[nsh][i][0]=a[i]/100;seen[nsh][i][1]=a[i]%100;}
 nsh++;
}
int order[400];
int sol[400][2]; int nsol=0;
int solve(int idx){
 if(idx==W*H){return 1;}
 int p=order[idx]; if(occ[p])return solve(idx+1);
 int x=p%W,y=p/W;
 for(int s=0;s<nsh;s++){
   int ok=1,cells[7];
   for(int i=0;i<7;i++){int nx=x+seen[s][i][0],ny=y+seen[s][i][1];
     if(nx>=W||ny>=H){ok=0;break;} int q=ny*W+nx; if(occ[q]){ok=0;break;} cells[i]=q;}
   if(!ok)continue;
   for(int i=0;i<7;i++)occ[cells[i]]=1;
   sol[nsol][0]=s; sol[nsol][1]=p; nsol++;
   if(solve(idx+1))return 1;
   nsol--;
   for(int i=0;i<7;i++)occ[cells[i]]=0;
 }
 return 0;
}
int main(int argc,char**argv){
 int wmax=atoi(argv[1]),hmax=atoi(argv[2]);
 int c[7][2];
 for(int r=0;r<4;r++){
   // rotate
   for(int i=0;i<7;i++){int t=piece[i][0];piece[i][0]=piece[i][1];piece[i][1]=-t;}
   addshape(piece);
   int m[7][2];for(int i=0;i<7;i++){m[i][0]=-piece[i][0];m[i][1]=piece[i][1];}
   addshape(m);
 }
 printf("shapes %d\n",nsh);
 for(int w=2;w<=wmax;w++)for(int h=2;h<=hmax;h++){
   if((w*h)%7)continue; if(w*h/7>60)continue;
   W=w;H=h;memset(occ,0,sizeof occ);nsol=0;
   for(int i=0;i<w*h;i++)order[i]=i;
   if(solve(0)){
     printf("TILE %dx%d pieces %d\n",w,h,w*h/7);
     int g[20][20];memset(g,0,sizeof g);
     for(int i=0;i<nsol;i++){int s=sol[i][0],p=sol[i][1];int x=p%W,y=p/W;for(int j=0;j<7;j++)g[y+seen[s][j][1]][x+seen[s][j][0]]=i+1;}
     for(int y=0;y<h;y++){for(int x=0;x<w;x++)printf("%2d ",g[y][x]);printf("\n");}
   }
 }
 return 0;
}
