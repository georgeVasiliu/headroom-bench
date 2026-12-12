#include <stdio.h>
int P[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
int shapes[8][7][2]; int nshapes;
void normshape(int cells[7][2],int out[7][2]){
    int mx=999,my=999;
    for(int i=0;i<7;i++){if(cells[i][0]<mx)mx=cells[i][0];if(cells[i][1]<my)my=cells[i][1];}
    for(int i=0;i<7;i++){out[i][0]=cells[i][0]-mx;out[i][1]=cells[i][1]-my;}
    for(int i=0;i<7;i++)for(int j=i+1;j<7;j++) if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){int a=out[i][0],b=out[i][1];out[i][0]=out[j][0];out[i][1]=out[j][1];out[j][0]=a;out[j][1]=b;}
}
void addshape(int s[7][2]){int n[7][2];normshape(s,n);for(int k=0;k<nshapes;k++){int same=1;for(int i=0;i<7;i++)if(shapes[k][i][0]!=n[i][0]||shapes[k][i][1]!=n[i][1]){same=0;break;}if(same)return;}for(int i=0;i<7;i++){shapes[nshapes][i][0]=n[i][0];shapes[nshapes][i][1]=n[i][1];}nshapes++;}
int main(){
  int cur[7][2];for(int i=0;i<7;i++){cur[i][0]=P[i][0];cur[i][1]=P[i][1];}
  for(int rot=0;rot<4;rot++){int nx[7][2];for(int i=0;i<7;i++){nx[i][0]=cur[i][1];nx[i][1]=-cur[i][0];}for(int i=0;i<7;i++){cur[i][0]=nx[i][0];cur[i][1]=nx[i][1];}addshape(cur);int mir[7][2];for(int i=0;i<7;i++){mir[i][0]=-cur[i][0];mir[i][1]=cur[i][1];}addshape(mir);}
  for(int s=0;s<nshapes;s++){printf("shape %d:",s);for(int i=0;i<7;i++)printf(" (%d,%d)",shapes[s][i][0],shapes[s][i][1]);printf("\n");}
  // count placements covering cell (0,0) in 28x7
  int W=28,H=7;int cnt=0;
  for(int s=0;s<nshapes;s++)for(int dx=-4;dx<W+4;dx++)for(int dy=-4;dy<H+4;dy++){int ok=1;int has=0;for(int i=0;i<7;i++){int x=shapes[s][i][0]+dx,y=shapes[s][i][1]+dy;if(x<0||x>=W||y<0||y>=H){ok=0;break;}if(x==0&&y==0)has=1;}if(ok&&has)cnt++;}
  printf("placements covering (0,0): %d\n",cnt);
  return 0;
}
