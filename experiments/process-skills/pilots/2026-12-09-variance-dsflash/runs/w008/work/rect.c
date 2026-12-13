#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
int W,H;
int shapes[8][7][2];
int ns=0;
int grid[64][64];
int sol[4096][3]; int nsol=0;
long long nodes=0, limit=20000000;
int found=0;
int order[64*64];
void build(){
 int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
 int cur[7][2]; memcpy(cur,P,sizeof(P));
 for(int r=0;r<4;r++){
   for(int i=0;i<7;i++){int x=cur[i][0],y=cur[i][1];cur[i][0]=y;cur[i][1]=-x;}
   // add cur and mirror
   for(int m=0;m<2;m++){
     int t[7][2]; int mx=99,my=99;
     for(int i=0;i<7;i++){t[i][0]=m? -cur[i][0]:cur[i][0]; t[i][1]=cur[i][1]; if(t[i][0]<mx)mx=t[i][0]; if(t[i][1]<my)my=t[i][1];}
     for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
     // dedupe
     int dup=0;
     for(int k=0;k<ns;k++){int ok=1; for(int i=0;i<7;i++){int f=0; for(int j=0;j<7;j++) if(shapes[k][j][0]==t[i][0]&&shapes[k][j][1]==t[i][1]){f=1;break;} if(!f){ok=0;break;}} if(ok)dup=1;}
     if(!dup){ for(int i=0;i<7;i++){shapes[ns][i][0]=t[i][0];shapes[ns][i][1]=t[i][1];} ns++; }
   }
 }
}
int solve(int rem){
 if(rem==0) return 1;
 if(nodes++>limit) return -1;
 // find first empty
 int bx=-1,by=-1;
 for(int y=0;y<H;y++){for(int x=0;x<W;x++) if(!grid[y][x]){bx=x;by=y;break;} if(bx>=0)break;}
 if(bx<0) return 0;
 for(int s=0;s<ns;s++) for(int pi=0;pi<7;pi++){
   int ox=bx-shapes[s][pi][0], oy=by-shapes[s][pi][1];
   int ok=1;
   for(int i=0;i<7;i++){int x=ox+shapes[s][i][0], y=oy+shapes[s][i][1]; if(x<0||y<0||x>=W||y>=H||grid[y][x]){ok=0;break;}}
   if(!ok)continue;
   for(int i=0;i<7;i++){int x=ox+shapes[s][i][0], y=oy+shapes[s][i][1]; grid[y][x]=1;}
   sol[nsol][0]=s;sol[nsol][1]=ox;sol[nsol][2]=oy;nsol++;
   int r=solve(rem-1);
   if(r==1) return 1;
   if(r==-1) return -1;
   nsol--;
   for(int i=0;i<7;i++){int x=ox+shapes[s][i][0], y=oy+shapes[s][i][1]; grid[y][x]=0;}
 }
 return 0;
}
int main(int argc,char**argv){
 build();
 W=atoi(argv[1]);H=atoi(argv[2]);
 if((W*H)%7){printf("%dx%d area not div by 7\n",W,H);return 0;}
 memset(grid,0,sizeof(grid));
 int r=solve(W*H/7);
 if(r==1){printf("%dx%d TILED\n",W,H);for(int i=0;i<nsol;i++)printf("%d %d %d\n",sol[i][0],sol[i][1],sol[i][2]);}
 else printf("%dx%d %s nodes=%lld\n",W,H, r==-1?"LIMIT":"NO", nodes);
 return 0;
}
