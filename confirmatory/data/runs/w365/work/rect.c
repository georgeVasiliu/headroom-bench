#include <stdio.h>
#include <string.h>
#include <stdlib.h>
int W,H;
unsigned char g[64*64];
int S[8][7][2]; int NS;
int norm(int c[7][2],int out[7][2]){
  int mx=99,my=99,i;
  for(i=0;i<7;i++){if(c[i][0]<mx)mx=c[i][0];if(c[i][1]<my)my=c[i][1];}
  for(i=0;i<7;i++){out[i][0]=c[i][0]-mx;out[i][1]=c[i][1]-my;}
  // sort
  for(i=0;i<7;i++)for(int j=i+1;j<7;j++) if(out[j][0]<out[i][0]||(out[j][0]==out[i][0]&&out[j][1]<out[i][1])){int a=out[i][0],b=out[i][1];out[i][0]=out[j][0];out[i][1]=out[j][1];out[j][0]=a;out[j][1]=b;}
  return 0;
}
int eq(int a[7][2],int b[7][2]){for(int i=0;i<7;i++)if(a[i][0]!=b[i][0]||a[i][1]!=b[i][1])return 0;return 1;}
void gen(){
  int cur[7][2]={{0,0},{0,1},{0,2},{0,3},{1,1},{2,0},{2,1}};
  int tmp[7][2],n2[7][2];
  NS=0;
  for(int r=0;r<4;r++){
    for(int i=0;i<7;i++){tmp[i][0]=cur[i][1];tmp[i][1]=-cur[i][0];}
    for(int i=0;i<7;i++)cur[i][0]=tmp[i][0],cur[i][1]=tmp[i][1];
    for(int m=0;m<2;m++){
      int t2[7][2];
      for(int i=0;i<7;i++){ if(m==0){t2[i][0]=cur[i][0];t2[i][1]=cur[i][1];} else {t2[i][0]=-cur[i][0];t2[i][1]=cur[i][1];} }
      norm(t2,n2);
      int dup=0; for(int k=0;k<NS;k++) if(eq(S[k],n2))dup=1;
      if(!dup){ for(int i=0;i<7;i++){S[NS][i][0]=n2[i][0];S[NS][i][1]=n2[i][1];} NS++; }
    }
  }
}
long nodes=0, nodeLimit=20000000;
int rec(){
  if(++nodes>nodeLimit) return -1;
  int pos=-1;
  for(int i=0;i<W*H;i++) if(!g[i]){pos=i;break;}
  if(pos<0) return 1;
  int x0=pos%W,y0=pos/W;
  for(int s=0;s<NS;s++)for(int a=0;a<7;a++){
    int ox=x0-S[s][a][0], oy=y0-S[s][a][1];
    int ok=1;
    for(int b=0;b<7;b++){int x=ox+S[s][b][0],y=oy+S[s][b][1];
      if(x<0||x>=W||y<0||y>=H||g[y*W+x]){ok=0;break;}}
    if(!ok)continue;
    for(int b=0;b<7;b++){int x=ox+S[s][b][0],y=oy+S[s][b][1];g[y*W+x]=s+1;}
    int r=rec(); if(r==1)return 1; if(r==-1)return -1;
    for(int b=0;b<7;b++){int x=ox+S[s][b][0],y=oy+S[s][b][1];g[y*W+x]=0;}
  }
  return 0;
}
int main(int argc,char**argv){
  gen(); printf("NS=%d\n",NS);
  int sizes[][2]={{7,4},{4,7},{7,7},{7,5},{5,7},{7,6},{7,8},{7,11},{7,14},{14,7},{8,7},{2,7},{7,2},{3,7},{7,3},{7,9},{7,10},{7,12},{7,13},{47,7},{7,47},{5,47},{47,5},{14,14},{21,7},{7,21},{28,7},{35,7},{47,14},{47,21},{6,7},{7,35},{47,4},{4,47},{47,3},{3,47},{47,6}};
  int n=sizeof(sizes)/sizeof(sizes[0]);
  for(int i=0;i<n;i++){
    W=sizes[i][0];H=sizes[i][1];
    if((W*H)%7){printf("%dx%d area not mult7\n",W,H);continue;}
    memset(g,0,sizeof(g)); nodes=0;
    int r=rec();
    printf("%dx%d -> %s nodes=%ld\n",W,H, r==1?"TILEABLE":(r==0?"no":"unknown"),nodes);
    fflush(stdout);
  }
  return 0;
}
