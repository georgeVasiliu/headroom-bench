#include <stdio.h>
#include <string.h>
#include <time.h>
int W,H,occ[64][64],rem,cnt; clock_t t0; int to;
int ori[8][7][2],nori;
int dfs(){
  if(rem==0)return 1;
  if((clock()-t0)>CLOCKS_PER_SEC*2) {to=1;return 0;}
  int bx=-1,by=-1;
  for(int y=0;y<H&&bx<0;y++)for(int x=0;x<W;x++)if(!occ[x][y]){bx=x;by=y;break;}
  for(int k=0;k<nori;k++)for(int a=0;a<7;a++){
    int dx=bx-ori[k][a][0],dy=by-ori[k][a][1],ok=1;
    for(int i=0;i<7;i++){int x=ori[k][i][0]+dx,y=ori[k][i][1]+dy;if(x<0||y<0||x>=W||y>=H||occ[x][y]){ok=0;break;}}
    if(!ok)continue;
    for(int i=0;i<7;i++)occ[ori[k][i][0]+dx][ori[k][i][1]+dy]=1;
    rem-=7;cnt++;
    int r=dfs();if(r==1)return 1;
    cnt--;rem+=7;
    for(int i=0;i<7;i++)occ[ori[k][i][0]+dx][ori[k][i][1]+dy]=0;
  }
  return 0;
}
void gen(){
  int base[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int seen[8][7][2];int ns=0;
  for(int r=0;r<4;r++)for(int m=0;m<2;m++){
    int t[7][2];
    for(int i=0;i<7;i++){int x=base[i][0],y=base[i][1];if(m)x=-x;for(int k=0;k<r;k++){int nx=y,ny=-x;x=nx;y=ny;}t[i][0]=x;t[i][1]=y;}
    int mx=99,my=99;for(int i=0;i<7;i++){if(t[i][0]<mx)mx=t[i][0];if(t[i][1]<my)my=t[i][1];}
    for(int i=0;i<7;i++){t[i][0]-=mx;t[i][1]-=my;}
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++)if(t[j][0]<t[i][0]||(t[j][0]==t[i][0]&&t[j][1]<t[i][1])){int a=t[i][0],b=t[i][1];t[i][0]=t[j][0];t[i][1]=t[j][1];t[j][0]=a;t[j][1]=b;}
    int dup=0;for(int k=0;k<ns;k++){int eq=1;for(int i=0;i<7;i++)if(seen[k][i][0]!=t[i][0]||seen[k][i][1]!=t[i][1]){eq=0;break;}if(eq){dup=1;break;}}
    if(!dup){for(int i=0;i<7;i++){seen[ns][i][0]=t[i][0];seen[ns][i][1]=t[i][1];}ns++;}
  }
  nori=ns;for(int k=0;k<ns;k++)for(int i=0;i<7;i++){ori[k][i][0]=seen[k][i][0];ori[k][i][1]=seen[k][i][1];}
}
int main(){gen();
  int ws[]={7,14,21,28,35,42,47,49,56};
  for(int a=0;a<9;a++)for(int b=0;b<9;b++){int w=ws[a],h=ws[b];if(w*h%7)continue;if(w>h)continue;W=w;H=h;memset(occ,0,sizeof occ);rem=w*h;cnt=0;to=0;t0=clock();int r=dfs();printf("%dx%d: %s\n",w,h,r?"TILE":(to?"TIMEOUT":"NO"));fflush(stdout);}
  /* also 5x47, 5x42 */
  int ws2[]={5,3,9,11,13,15,4,6};
  for(int a=0;a<8;a++)for(int b=0;b<9;b++){int w=ws2[a],h=ws[b];if(w*h%7)continue;W=w;H=h;memset(occ,0,sizeof occ);rem=w*h;cnt=0;to=0;t0=clock();int r=dfs();printf("%dx%d: %s\n",w,h,r?"TILE":(to?"TIMEOUT":"NO"));fflush(stdout);}
}
